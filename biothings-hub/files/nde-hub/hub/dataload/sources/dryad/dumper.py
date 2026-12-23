import os.path

import biothings
import config
from hub.dataload.crawler_dumper import SPIDER_COMMAND, CrawlerDumper, kubernetes_crawler_url
from urllib3 import disable_warnings
from urllib3.exceptions import InsecureRequestWarning

biothings.config_for_app(config)
from config import DATA_ARCHIVE_ROOT

# Disable InsecureRequestWarning: Unverified HTTPS request is being made to host
disable_warnings(InsecureRequestWarning)


class DryadDumper(CrawlerDumper):
    SRC_NAME = "dryad"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 5 1 * *"  # Every 1st day of the month at 5:00 AM
    UNCOMPRESS = True
    SRC_URLS = [
        kubernetes_crawler_url(SRC_NAME, command=SPIDER_COMMAND)
        # Previous Docker setup (DockerContainerDumper):
        # f'docker://{DOCKER_CONNECTION}?image=nde-crawlers-{SRC_NAME}-crawler&tag=latest&path=/data/{SRC_NAME}_crawled/data.ndjson&dump_command="/home/biothings/run-spider.sh"&container_name={SRC_NAME}_dumper&keep_container=false'
    ]
