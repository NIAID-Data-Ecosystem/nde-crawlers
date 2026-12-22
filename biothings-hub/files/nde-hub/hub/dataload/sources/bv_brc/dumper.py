import os.path

import biothings
import config
from hub.dataload.crawler_dumper import CrawlerDumper
from urllib3 import disable_warnings
from urllib3.exceptions import InsecureRequestWarning

biothings.config_for_app(config)
from config import DATA_ARCHIVE_ROOT, KUBERNETES_CONNECTION, KUBERNETES_NAMESPACE

# Disable InsecureRequestWarning: Unverified HTTPS request is being made to host
disable_warnings(InsecureRequestWarning)


class BV_BRC_Dumper(CrawlerDumper):
    SRC_NAME = "bv_brc"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 8 * * 6"  # Every Saturday at 8:00 AM
    UNCOMPRESS = True
    SRC_URLS = [
        # A Kubernetes name cannot contain "_": the PodTemplate is named after the source with "-".
        f"k8s://{KUBERNETES_CONNECTION}?namespace={KUBERNETES_NAMESPACE}&podtemplate=bv-brc-crawler-template&path=/data/{SRC_NAME}_crawled/data.ndjson"
        # Previous Docker setup (DockerContainerDumper):
        # f'docker://{DOCKER_CONNECTION}?image=nde-crawlers-{SRC_NAME}-crawler&tag=latest&path=/data/{SRC_NAME}_crawled/data.ndjson&dump_command="/home/biothings/run-api-crawler.sh"&container_name={SRC_NAME}_dumper&keep_container=false'
    ]
