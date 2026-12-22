import json
import os.path

import biothings
import config
from hub.dataload.crawler_dumper import CrawlerDumper
from urllib3 import disable_warnings
from urllib3.exceptions import InsecureRequestWarning

biothings.config_for_app(config)
from config import DATA_ARCHIVE_ROOT, KUBERNETES_CONNECTION, KUBERNETES_NAMESPACE

disable_warnings(InsecureRequestWarning)


class NCBI_VIRUS_Dumper(CrawlerDumper):
    SRC_NAME = "ncbi_virus"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 20 * * 6"  # Every Saturday at 8:00 PM
    UNCOMPRESS = True
    # Docker setup only (see SRC_URLS): on Kubernetes the PodTemplate declares the volumes.
    VOLUMES = {"/opt/nde/cache": {"bind": "/cache", "mode": "rw"}}
    SRC_URLS = [
        # A Kubernetes name cannot contain "_": the PodTemplate is named after the source with "-".
        f"k8s://{KUBERNETES_CONNECTION}?namespace={KUBERNETES_NAMESPACE}&podtemplate=ncbi-virus-crawler-template&path=/data/{SRC_NAME}_crawled/data.ndjson"
        # Previous Docker setup (DockerContainerDumper):
        # f"docker://{DOCKER_CONNECTION}?image=nde-crawlers-{SRC_NAME}-crawler&tag=latest"
        # f"&path=/data/{SRC_NAME}_crawled/data.ndjson"
        # '&dump_command="/home/biothings/run-api-crawler.sh"'
        # f"&container_name={SRC_NAME}_dumper&keep_container=false"
        # f"&volumes={json.dumps(VOLUMES)}"
    ]
