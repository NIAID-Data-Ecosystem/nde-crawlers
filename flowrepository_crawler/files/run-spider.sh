#!/bin/sh

# this is so that we can write to stdout and stderr
# if we have cron run this as the biothings user, we can't have stdout and stderr
(
    cd /home/biothings || exit
    
    # https://github.com/john-kurkowski/tldextract/blob/master/tldextract/cache.py#L66
    # pass optional flag for caching
    while getopts "s:" opt; do
      case $opt in
        s)
          SPIDER_NAME=$OPTARG
          export TLDEXTRACT_CACHE="/cache/$SPIDER_NAME/.cache"
          ;;
      esac
    done
    
    export PYTHONPATH="."
    export SCRAPY_SETTINGS_MODULE="settings"
    # the crawl replaces release.txt only when it saves its records
    release=$(cat /data/flowrepository_crawled/release.txt 2>/dev/null)
    # only one instance will be running at a time
    # If the hub is restarted and we need to connect back to the container, this command will wait until the container is finished running and continue the dump process. 
    flock --verbose --nonblock /crawler.lock \
      su -c '/home/biothings/venv/bin/scrapy runspider spider.py' biothings ||
      flock --verbose /crawler.lock -c 'echo "failed to acquire lock, skipping crawling process"'
    # exit non-zero so the hub's dump fails instead of picking up an old data.ndjson
    if [ "$(cat /data/flowrepository_crawled/release.txt 2>/dev/null)" = "$release" ]; then
      echo "no new release was saved" >&2
      exit 1
    fi
) > /proc/1/fd/1 2> /proc/1/fd/2
