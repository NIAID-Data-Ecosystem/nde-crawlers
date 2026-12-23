# We can remove this line below after switched to biothings 0.11.x branch
# and remove the config_hub.py file completely
import logging
import os
import urllib.parse

from biothings.utils.loggers import setup_default_log
from config_hub import *  # noqa

mongo_host = os.environ.get("MONGO_HOST", "su09:27017,su11:27017/?replicaSet=rs0biothings")
mongo_parsed = urllib.parse.urlparse(f"mongodb://{mongo_host}")
data_folder = os.environ.get("DATA_FOLDER", "/data/nde-hub")

# Defaults for utils/citations.py. Empty means unauthenticated NCBI calls
# (lower rate limit). Skipped if already defined.
if 'GEO_API_KEY' not in dir():
    GEO_API_KEY = os.environ.get('GEO_API_KEY', '')
if 'GEO_EMAIL' not in dir():
    GEO_EMAIL = os.environ.get('GEO_EMAIL', '')

# GitHub token for utils/corrections.py. Empty means unauthenticated calls
# (60 req/hour instead of 5000). Skipped if already defined.
if 'token' not in dir():
    token = os.environ.get('CORRECTIONS_GITHUB_TOKEN', '')

# create directories in case volume changed
for _ in ["datasources", "plugins", "dataupload", "diff", "logs", "release", "cache", "run", "esbackup"]:
    os.makedirs(f"{data_folder}/{_}", exist_ok=True)

# hijack the loading progress so that the proper keys are in place before running hub
ssh_key_file = f"{data_folder}/ssh_host_key"
if not os.path.isfile(ssh_key_file):
    if os.path.exists(ssh_key_file):
        raise FileExistsError(f"{ssh_key_file} exists but is not a regular file")

    from cryptography.hazmat.primitives import serialization as crypto_ser
    from cryptography.hazmat.primitives.asymmetric import rsa as pk

    print("Generating SSH Keys for BioThings Hub...")
    privkey = pk.generate_private_key(65537, 2048)
    with open(ssh_key_file, "wb") as f:
        f.write(
            privkey.private_bytes(crypto_ser.Encoding.PEM, crypto_ser.PrivateFormat.OpenSSH, crypto_ser.NoEncryption())
        )
    pubkey = privkey.public_key().public_bytes(crypto_ser.Encoding.OpenSSH, crypto_ser.PublicFormat.OpenSSH)
    with open(f"{ssh_key_file}.pub", "wb") as f:
        f.write(pubkey)
    print("SSH Key has been generated, Public Key:\n")
    print(pubkey.decode("ASCII"))
    print()
    del privkey, pubkey, crypto_ser, pk

DATA_ARCHIVE_ROOT = f"{data_folder}/datasources"
DATA_PLUGIN_FOLDER = f"{data_folder}/plugins"
DATA_UPLOAD_FOLDER = f"{data_folder}/dataupload"

DIFF_PATH = f"{data_folder}/diff"
RELEASE_PATH = f"{data_folder}/release"
CACHE_FOLDER = f"{data_folder}/cache"
ES_BACKUPS_FOLDER = f"{data_folder}/esbackup"
# used for biostudies
SITEMAP_URLS = f"{data_folder}/sitemap_urls"

LOG_FOLDER = f"{data_folder}/logs"
LOG_LEVEL = logging.INFO
logger = setup_default_log("hub", LOG_FOLDER, level=LOG_LEVEL)

# setup_default_log sets the level on the root logger and on "hub", but leaves the
# root StreamHandler at NOTSET. A parent's level is not consulted when a child
# propagates, so DEBUG records from the loggers biothings creates for itself
# (upload_<source>, dumper_<source>, which default to DEBUG) still reach the
# console and therefore journald. Gating the handler is what makes LOG_LEVEL
# apply to those too. Per-source log files keep their own level and stay verbose.
for _handler in logging.getLogger().handlers:
    _handler.setLevel(LOG_LEVEL)

RUN_DIR = f"{data_folder}/run"

DATA_SRC_SERVER = mongo_parsed.hostname or "localhost"
DATA_SRC_PORT = 27017
# DATA_SRC_PORT = mongo_parsed.port or 27017
DATA_SRC_DATABASE = "nde_hub_src"
DATA_SRC_SERVER_USERNAME = urllib.parse.unquote(mongo_parsed.username) if mongo_parsed.username else ""
DATA_SRC_SERVER_PASSWORD = urllib.parse.unquote(mongo_parsed.password) if mongo_parsed.password else ""

DATA_TARGET_SERVER = DATA_SRC_SERVER
DATA_TARGET_PORT = DATA_SRC_PORT
DATA_TARGET_DATABASE = "nde_hub"
DATA_TARGET_SERVER_USERNAME = DATA_SRC_SERVER_USERNAME
DATA_TARGET_SERVER_PASSWORD = DATA_SRC_SERVER_PASSWORD

# FIXME: deal with other uri later
DATA_HUB_DB_DATABASE = "nde_hub_hubdb"
HUB_DB_BACKEND = {
    "module": "biothings.utils.mongo",
    "uri": mongo_parsed.geturl(),
}

CONFIG_READONLY = False

# FIXME: deal with the version issue
# At least for BIOTHINGS_VERSION, it is trying to use the git repo version
# which does not seem to make sense
# BIOTHINGS_VERSION = "0.12.x"

# SSH port for hub console
HUB_SSH_PORT = 19522
HUB_API_PORT = 19580
READONLY_HUB_API_PORT = 19581

# Hub name/icon url/version, for display purpose
HUB_NAME = os.environ.get('HUB_NAME', 'NDE Data Hub')
HUB_ICON = "https://biothings.io/static/img/sdk-icon.svg"

USE_RELOADER = True  # so no need to restart hub when a datasource has changed

MAX_QUEUED_JOBS = 1

# True: the Hub registers no dumper schedule, so a dump only starts when someone asks for it. For test Hubs, which
# would otherwise start most crawlers every Saturday. The nde-hub chart of biothings-infra sets the variable.
SKIP_DUMPER_SCHEDULE = os.environ.get("SKIP_DUMPER_SCHEDULE", "").lower() == "true"

# Image of the crawlers of the k8s:// sources: one repository holds every crawler, tagged <SRC_NAME>-<tag>. On EKS the
# nde-hub chart of biothings-infra sets both variables, with the tag of the nde-crawlers commit the Hub runs. Left
# empty, a source runs whatever image and command its PodTemplate names (see KUBERNETES_CONFIG below).
CRAWLER_IMAGE_REPOSITORY = os.environ.get("CRAWLER_IMAGE_REPOSITORY", "")
CRAWLER_IMAGE_TAG = os.environ.get("CRAWLER_IMAGE_TAG", "")


# cleanup config namespace
del os, urllib, setup_default_log, mongo_host, mongo_parsed

# This is the root data folder from output files NDEFileSystemDumper
# is monitoring, where all crawlers save output files
CRAWLER_OUTPUT_DATA_ROOT = "/data"

# Service-account JSON the mdc dumper reads Make Data Count releases
# from BigQuery with. Set it in config_local.py; the dumper is disabled without it.
MDC_GOOGLE_CREDENTIALS = None

# Google Sheets the curated lookup files are refreshed from before each upload
# (utils/drive_lookups.py): {stage name: spreadsheet id}, read with the service
# account key file. Set both in config_local.py: the sheet IDs stay out of this
# public repository. Left unset, every stage reads its local lookup files.
GOOGLE_SERVICE_ACCOUNT_FILE = None
LOOKUP_SPREADSHEETS = {}

# Docker server that runs the crawlers of the docker:// sources: the name of an entry of DOCKER_CONFIG, which
# config_local.py defines. The dumpers put it in their connection string as docker://{DOCKER_CONNECTION}?...
# Set it to "localhost" in config_local.py to run the crawlers on the Docker of the machine of the Hub.
# Not the same as DOCKER_HOST, a biothings setting that replaces the connection of every Docker dumper.
DOCKER_CONNECTION = "su07"

# Used by KubernetesJobDumper. The Hub runs in the same cluster as the crawlers,
# so it authenticates with its pod ServiceAccount; no kubeconfig needed.
KUBERNETES_CONFIG = {
    "in-cluster": {"in_cluster": True},
}

# Cluster and namespace that run the crawlers of the k8s:// sources. KUBERNETES_CONNECTION is the name of an entry of
# KUBERNETES_CONFIG; the namespace holds the PodTemplates of the crawlers. The dumpers put both in their connection
# string as k8s://{KUBERNETES_CONNECTION}?namespace={KUBERNETES_NAMESPACE}&...
# Override them in config_local.py. Not the same as KUBERNETES_HOST, a biothings setting that replaces the
# connection of every Kubernetes dumper.
KUBERNETES_CONNECTION = "in-cluster"
KUBERNETES_NAMESPACE = "nde-hub-nonprod"

# PodTemplate shared by every crawler (nde-crawler chart of biothings-infra). A source with its own settings there
# gets its own PodTemplate, <SRC_NAME>-crawler-template with "_" written as "-", which is tried first.
CRAWLER_POD_TEMPLATE = "nde-crawler-template"

# Allow to override any default settings with a config_local.py file
try:
    from config_local import *  # noqa
except ImportError:
    pass
