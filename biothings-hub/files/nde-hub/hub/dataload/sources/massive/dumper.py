import json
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


class MassiveDumper(CrawlerDumper):
    SRC_NAME = "massive"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 16 * * 6"  # Every Saturday at 4:00 PM
    UNCOMPRESS = True
    # Keep the crawler's SQL and dataset-page caches on the host. In the container's own
    # volume they are deleted with the container after every successful dump.
    # Docker setup only (see SRC_URLS): on Kubernetes the PodTemplate declares the volumes.
    VOLUMES = {"/opt/nde/cache": {"bind": "/cache", "mode": "rw"}}
    SRC_URLS = [
        f"k8s://{KUBERNETES_CONNECTION}?namespace={KUBERNETES_NAMESPACE}&podtemplate={SRC_NAME}-crawler-template&path=/data/{SRC_NAME}_crawled/data.ndjson"
        # Previous Docker setup (DockerContainerDumper):
        # f'docker://{DOCKER_CONNECTION}?image=nde-crawlers-{SRC_NAME}-crawler&tag=latest&path=/data/{SRC_NAME}_crawled/data.ndjson&dump_command="/home/biothings/run-api-crawler.sh"&container_name={SRC_NAME}_dumper&keep_container=false&volumes={json.dumps(VOLUMES)}'
    ]
