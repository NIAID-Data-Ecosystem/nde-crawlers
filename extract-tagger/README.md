# extract-tagger

[JensenLab's tagger](https://github.com/larsjuhljensen/tagger), the engine and dictionary behind EXTRACT
(`tagger.jensenlab.org`), in a container that answers EXTRACT's `GetEntities` requests. The hub's
`descriptions` stage mines species and diseases from descriptions with it, at `EXTRACT_URL`. The public
service answers the same requests, but refuses the hub's volume and long texts.

## Build and run

On the machine that runs the hub, from the repository's root:

```
docker build -t nde-extract-tagger extract-tagger
docker run -d --name nde-extract-tagger --restart unless-stopped -p 127.0.0.1:8020:8020 nde-extract-tagger
```

The build clones the tagger at a pinned commit, applies [tagger_swig.patch](tagger_swig.patch), compiles
its Python module, and downloads the dictionary (389 MB) into the image (1.0 GB).

The container answers about 40 seconds after it starts, once the dictionary is loaded: `docker ps` shows
it as `healthy` from then on. It holds about 2.8 GiB of memory, shared by its worker processes.

## Pointing the hub at it

The hub reads the URL from `EXTRACT_URL` in its config (`config_local.py`). The default,
`http://localhost:8020/GetEntities`, fits a hub that runs on the host, with the `docker run` above.

A hub in a container has its own `localhost`. Put the two containers on one network instead, and leave
the tagger's port unpublished:

```
docker network create nde-extract
docker network connect nde-extract <hub container>
docker run -d --name nde-extract-tagger --restart unless-stopped --network nde-extract nde-extract-tagger
```

and set `EXTRACT_URL = "http://nde-extract-tagger:8020/GetEntities"`.

The hub retries a request that gets no answer 4 times over 7 seconds, then skips the record and asks
again an hour later. Start the tagger, and wait for `healthy`, before starting uploads.

## Requests

`POST` (URL-encoded form) or `GET /GetEntities`. `GET` suits short texts only: gunicorn refuses a
request line over 4,094 bytes.

| Field | Value |
|---|---|
| `document` | the text to tag |
| `entity_types` | space-separated type codes: `-2` organisms (NCBI Taxonomy), `-26` diseases (Disease Ontology); the [tagger README](https://github.com/larsjuhljensen/tagger#types) lists the others |
| `format` | `tsv`, the default and the only format served |

```
$ curl -s -d 'document=Mus musculus with tuberculosis' -d 'entity_types=-2 -26' -d format=tsv http://localhost:8020/GetEntities
Mus musculus	-2	10090
Mus musculus	-2	39442
tuberculosis	-26	DOID:399
```

The answer has one `matched text<TAB>entity type<TAB>identifier` line per distinct match, and is empty
when nothing matches.

## Differences from EXTRACT

- Only rows of the requested types are returned. EXTRACT also returns the proteins of the organisms it
  detects in the text. They are still tagged here, because they decide which name wins where two overlap.
- Whitespace inside a matched text is collapsed to one space. EXTRACT writes a match that spans a newline
  on two lines, which breaks the row.
- Rows come in the order of their first mention. EXTRACT's order is arbitrary.
- The dictionary is the one published on 2024-09-13. EXTRACT's own stop list has entries it lacks, so a
  few names EXTRACT skips are tagged here: 8 in 5,127 answers compared, and none the other way.

## Settings

| Setting | Default | Use |
|---|---|---|
| `GUNICORN_CMD_ARGS` (environment) | `--preload --bind 0.0.0.0:8020 --workers 4 --threads 4 --worker-tmp-dir /dev/shm --no-control-socket` | gunicorn's options. Keep `--preload`: without it every worker loads its own copy of the dictionary |
| `TAGGER_DICTIONARY` (environment) | `/opt/tagger/dictionary` | directory with `tagger_entities.tsv`, `tagger_names.tsv` and `tagger_global.tsv`, e.g. a mounted volume with another dictionary |
| `TAGGER_COMMIT` (build argument) | `3773f783…`, the last upstream commit (2022-07-20) | tagger version |
| `DICTIONARY_URL`, `DICTIONARY_SHA256` (build arguments) | `tagger_dictionary.tar.gz` of 2024-09-13 | dictionary version |

The dictionary's URL carries no version. When JensenLab replaces the file, the build fails on the checksum:
set `DICTIONARY_SHA256` to the new file's `sha256sum` to take the new dictionary. Answers the hub has
already cached keep the old dictionary's results.
