#!/bin/sh

# this is so that we can write to stdout and stderr
# if we have cron run this as the biothings user, we can't have stdout and stderr
(
    cd /home/biothings || exit
    export PYTHONPATH="."
    # the crawl replaces release.txt only when it saves its records
    release=$(cat /data/omicsdi_crawled/release.txt 2>/dev/null)
    # only one instance will be running at a time
    # If the hub is restarted and we need to connect back to the container, this command will wait until the container is finished running and continue the dump process.
    flock --verbose --nonblock /crawler.lock \
      su -c '/home/biothings/venv/bin/python3.10 ndjson.py' biothings ||
      flock --verbose /crawler.lock -c 'echo "failed to acquire lock, skipping crawling process"'
    # exit non-zero so the hub's dump fails instead of picking up an old, possibly partial data.ndjson
    if [ "$(cat /data/omicsdi_crawled/release.txt 2>/dev/null)" = "$release" ]; then
      echo "no new release was saved" >&2
      exit 1
    fi
) > /proc/1/fd/1 2> /proc/1/fd/2
