import os.path

import biothings
import config
from hub.dataload.crawler_dumper import CrawlerDumper

biothings.config_for_app(config)
from config import DATA_ARCHIVE_ROOT, KUBERNETES_CONNECTION, KUBERNETES_NAMESPACE


class ARK_Dumper(CrawlerDumper):
    SRC_NAME = "ark"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 16 * * 6"  # Every Saturday at 4:00 PM
    SRC_URLS = [
        f"k8s://{KUBERNETES_CONNECTION}?namespace={KUBERNETES_NAMESPACE}&podtemplate={SRC_NAME}-crawler-template&path=/data/{SRC_NAME}_crawled/data.ndjson"
        # Previous Docker setup (DockerContainerDumper):
        # f'docker://{DOCKER_CONNECTION}?image=nde-crawlers-{SRC_NAME}-crawler&tag=latest&path=/data/{SRC_NAME}_crawled/data.ndjson&dump_command="/home/biothings/run-api-crawler.sh"&container_name={SRC_NAME}_dumper&keep_container=false'
    ]
