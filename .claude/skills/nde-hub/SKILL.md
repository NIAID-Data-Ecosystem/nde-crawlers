---
name: nde-hub
description: Start, watch and check dumps and uploads on the production NDE hub, and read its logs, job history and loaded records. Use when asked to dump or upload a source in production, to follow or debug a running job, or to check what a source loaded. Not for a hub running locally, and not for changing crawler or uploader code.
---

# /nde-hub — run and watch jobs on the production hub

Invocation: `/nde-hub [what to do]`, for example `/nde-hub dump usidnet` or `/nde-hub what is running`

## Setup

- `NDE_HUB_URL` holds the hub's address. If it isn't set, ask the user for it and have it added under `env` in `~/.claude/settings.json`. This repo is public: never write the address into it.
- `hub.sh` means `${CLAUDE_SKILL_DIR}/hub.sh`. It runs `biothings-cli hub` against `NDE_HUB_URL` through `uvx`, so [uv](https://docs.astral.sh/uv/) must be installed. Don't call `biothings-cli hub` directly: without an address it uses a local hub.

## Tools

| Task | Command |
|---|---|
| Start a dump or upload | `hub.sh run --no-wait dump <source>` |
| Wait for a job to finish | `hub.sh history <id> --wait`, as a background task |
| What is running | `hub.sh history --running`; `hub.sh jobs` for the step each worker is on |
| Why a job failed | `hub.sh history <id> -v` |
| Release, status, dates (UTC) and record count of each source | `hub.sh run source_summary` |
| Dump and upload logs | `curl -s "$NDE_HUB_URL/log/dataload/dump_<source>.log?lines=100"`, or `upload_<source>.log` |
| Live log of the whole hub | `sudo journalctl -f -u nde_hub`, on the hub's server only, as a background task. Keep this exact form: sudo may allow no other |
| Contents of the loaded records | `mongosh`, see [Check the result](#check-the-result) |

`source_summary` prints every source. For one:

```sh
hub.sh run source_summary | sed -n '/^  "<source>": {/,/^  }/p'
```

`hub.sh help <command>` describes a command as this hub has it; read it before using a command that isn't listed here. The [CLI tutorial](https://docs.biothings.io/en/latest/tutorial/cli.html#run-commands-on-a-running-hub) covers the rest. Options of `run` itself go before the hub's command, as `--no-wait` does above.

A crawler's own output isn't in these logs. It stays in the crawler's container.

## Settings

Read these in [config.py](../../../biothings-hub/files/nde-hub/config.py) each time instead of assuming their values:

| Setting | What it is |
|---|---|
| `mongo_host` | MongoDB address, to put after `mongodb://` |
| `DATA_SRC_DATABASE` | database with each source's records, in a collection named after the source, and its archives |
| `DATA_HUB_DB_DATABASE` | database with the state of each source's dump and upload, in `src_dump` |
| `LOG_FOLDER` | log files on the hub's server |
| `DATA_ARCHIVE_ROOT` | downloaded crawl files on the hub's server |

The server can override them. If something isn't where `config.py` says, ask the hub: `hub.sh run config LOG_FOLDER`.

## Start and watch a job

1. Note the source's record count and dates from `source_summary`. Check with `history --running` that it isn't running already.
2. Start the job with `--no-wait` and keep the ID it prints. If the hub doesn't answer in time, look in `history` before trying again: the job may have started.
3. Run `hub.sh history <id> --wait` as a background task, one per job. It ends when the job ends, with an error code if the job failed, and it keeps trying for 15 minutes if the hub can't be reached. Don't poll as well.
4. For a dump that crawls in a container, read the end of the dump log. `Can not find an existing container` means a new container, which runs the current image. Without that line, the dump is using a container that was already there, with the code it was made with. Tell the user.
5. A successful dump with new data starts its upload within seconds, as a separate job: `upload_src('<source>')`. Find its ID with `hub.sh history --search <source>` and wait for it the same way.

## Check the result

A finished job doesn't prove there is new data. A failed dump leaves the old records in place, and `source_summary` can still show an earlier success.

1. In `source_summary`, the download and upload dates must be later than the start of the job. Compare the record count with the one from before.
2. Read the upload log for errors. [utils/CLAUDE.md](../../../biothings-hub/files/nde-hub/utils/CLAUDE.md) explains the lines of the upload pipeline.
3. Compare the records with those they replaced, which the upload log names: `Renaming collection '<source>' to '<source>_archive_…'`. This counts the records that have each field:

   ```sh
   mongosh --quiet "mongodb://<mongo_host>" --eval '
     const s = db.getSiblingDB("<DATA_SRC_DATABASE>");
     const fields = ["name", "description", "species", "infectiousAgent", "healthCondition", "measurementTechnique", "topicCategory", "citation", "funding", "author"];
     const group = {_id: null, records: {$sum: 1}};
     for (const f of fields) group[f] = {$sum: {$cond: [{$gt: ["$" + f, null]}, 1, 0]}};
     for (const c of ["<archive collection>", "<source>"]) print(c, JSON.stringify(s[c].aggregate([{$group: group}]).toArray()[0]));'
   ```

   Over a few million records, put `{$sample: {size: 400000}}` before the `$group` and compare shares.
4. Look at a few records behind every change you can't explain. Report counts before and after, and say what you didn't check.

MongoDB is for reading only.

## After an interruption

- **New session:** the background waits are gone, the jobs aren't. List them with `history --running` and start a wait for each.
- **Hub restart:** it cancels the running dumps and uploads and empties `history`. A crawl goes on in its container: issue the same dump again, once the user agrees, and it attaches to that crawl.

## Ask the user first

- Starting or stopping a dump, upload or build, unless they just asked for it. Report a failed job before you repeat it.
- Restarting the hub, or pulling into its checkout. A changed `.py` file restarts it.
- Removing a container, and anything the CLI refuses without `--yes`.

## Never

- Read or print `config_local.py`, `api_secret.py` or key files. `cat *.py` in a crawler's folder prints them too, so name the files you read.
- Put server names or addresses in commits, pull requests or comments.
