import os.path

import biothings
import config
from hub.dataload.crawler_dumper import CrawlerDumper, kubernetes_crawler_url

biothings.config_for_app(config)
from config import DATA_ARCHIVE_ROOT


class VDJ_Dumper(CrawlerDumper):
    SRC_NAME = "vdj"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 20 * * 6"  # Every Saturday at 8:00 PM
    SRC_URLS = [
        kubernetes_crawler_url(SRC_NAME)
        # Previous Docker setup (DockerContainerDumper):
        # f'docker://{DOCKER_CONNECTION}?image=nde-crawlers-{SRC_NAME}-crawler&tag=latest&path=/data/{SRC_NAME}_crawled/data.ndjson&dump_command="/home/biothings/run-api-crawler.sh"&container_name={SRC_NAME}_dumper&keep_container=false'
    ]
