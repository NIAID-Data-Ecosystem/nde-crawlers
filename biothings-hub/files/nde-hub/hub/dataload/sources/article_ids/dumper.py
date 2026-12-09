"""Article id mappings for the citations and mdc stages: Europe PMC's DOI-PMID-PMCID
file and NCBI's PMC id list.

https://ftp.ebi.ac.uk/pub/databases/pmc/DOI/
https://ftp.ncbi.nlm.nih.gov/pub/pmc/
"""

import os

import biothings
import config

biothings.config_for_app(config)
from biothings.hub.dataload.dumper import LastModifiedHTTPDumper
from config import DATA_ARCHIVE_ROOT


class ArticleIdsDumper(LastModifiedHTTPDumper):
    SRC_NAME = "article_ids"
    SRC_ROOT_FOLDER = os.path.join(DATA_ARCHIVE_ROOT, SRC_NAME)
    # EBI over HTTP: its HTTPS server refuses most connections.
    SRC_URLS = [
        "http://ftp.ebi.ac.uk/pub/databases/pmc/DOI/PMID_PMCID_DOI.csv.gz",
        "https://ftp.ncbi.nlm.nih.gov/pub/pmc/PMC-ids.csv.gz",
    ]
    SCHEDULE = "0 6 * * 2"  # Tuesdays at 06:00
    ARCHIVE = False  # both files stay in one folder when only one changes
