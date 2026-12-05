"""Article id mappings, read through utils.article_ids.

  article_ids_doi    {"_id": <doi>, "pmid": <pmid>, "pmcid": <pmcid, when listed>}
                     from Europe PMC's PMID_PMCID_DOI.csv.gz: PMID, PMCID, DOI (a doi.org URL)
  article_ids_pmcid  {"_id": <pmcid>, "pmid": <pmid>}
                     from NCBI's PMC-ids.csv.gz, which has PMCID and PMID among its columns
Rows without a PMID are skipped. An id listed with several different PMIDs becomes
{"_id", "pmid": None, "pmids": [...]}.
"""

import csv
import gzip
import os
import re
from collections import Counter

import biothings
import config

biothings.config_for_app(config)
from biothings.hub.dataload.uploader import BaseSourceUploader
from biothings.utils.storage import MergerStorage
from config import logger
from utils.article_ids import DOI_COLLECTION, PMCID_COLLECTION, normalize_doi

EUROPEPMC_FILE = "PMID_PMCID_DOI.csv.gz"
NCBI_FILE = "PMC-ids.csv.gz"
_DIGITS = re.compile(r"[0-9]+")
_PMCID = re.compile(r"PMC[0-9]+")


def _rows(path, columns):
    """The `columns` of each row of the gzipped CSV at `path`."""
    with gzip.open(path, "rt", newline="", encoding="utf-8", errors="replace") as handle:
        reader = csv.DictReader(handle)
        if missing := set(columns) - set(reader.fieldnames or ()):
            raise ValueError(f"{path} lacks columns {sorted(missing)}; has {reader.fieldnames}")
        for row in reader:
            yield [row[column] or "" for column in columns]


def load_doi_ids(path):
    """Yield one document per row with a DOI and a PMID."""
    counts = Counter()
    for pmid, pmcid, doi in _rows(path, ("PMID", "PMCID", "DOI")):
        counts["rows"] += 1
        if not _DIGITS.fullmatch(pmid) or not (doi := normalize_doi(doi)):
            continue
        doc = {"_id": doi, "pmid": pmid}
        if _PMCID.fullmatch(pmcid):
            doc["pmcid"] = pmcid
        counts["documents"] += 1
        yield doc
    logger.info("Article ids %s: %s", os.path.basename(path), " ".join(f"{k}={v}" for k, v in sorted(counts.items())))


def load_pmcid_ids(path):
    """Yield one document per row with a PMCID and a PMID."""
    counts = Counter()
    for pmid, pmcid in _rows(path, ("PMID", "PMCID")):
        counts["rows"] += 1
        if not _DIGITS.fullmatch(pmid) or not _PMCID.fullmatch(pmcid):
            continue
        counts["documents"] += 1
        yield {"_id": pmcid, "pmid": pmid}
    logger.info("Article ids %s: %s", os.path.basename(path), " ".join(f"{k}={v}" for k, v in sorted(counts.items())))


class ArticleIdsStorage(MergerStorage):
    """Merges an id that reappears in its file. Different PMIDs leave it unresolved."""

    merges = ambiguous = 0

    @staticmethod
    def merge_func(new, existing, **kwargs):
        ArticleIdsStorage.merges += 1
        pmids = set(existing.get("pmids") or [existing["pmid"]]) | set(new.get("pmids") or [new["pmid"]])
        if len(pmids) > 1:
            if existing.get("pmid"):
                ArticleIdsStorage.ambiguous += 1
            # MergerStorage applies the merge with $set, so fields are nulled, not removed.
            merged = {"_id": existing["_id"], "pmid": None, "pmids": sorted(pmids, key=int)}
            if "pmcid" in existing or "pmcid" in new:
                merged["pmcid"] = None
            return merged
        return {**new, **existing}

    def process(self, *args, **kwargs):
        ArticleIdsStorage.merges = ArticleIdsStorage.ambiguous = 0
        total = super().process(*args, **kwargs)
        self.logger.info(
            "Merged %s reappearing ids; %s have several PMIDs", ArticleIdsStorage.merges, ArticleIdsStorage.ambiguous
        )
        return total


class ArticleIdsDOIUploader(BaseSourceUploader):
    name = DOI_COLLECTION
    main_source = "article_ids"
    storage_class = ArticleIdsStorage
    keep_archive = 0  # a reload can come from the dump folder

    __metadata__ = {
        "src_meta": {
            "url": "https://ftp.ebi.ac.uk/pub/databases/pmc/DOI/",
            "description": "Europe PMC's mapping of DOIs to PMIDs and PMCIDs",
        }
    }

    def load_data(self, data_folder):
        yield from load_doi_ids(os.path.join(data_folder, EUROPEPMC_FILE))


class ArticleIdsPMCIDUploader(BaseSourceUploader):
    name = PMCID_COLLECTION
    main_source = "article_ids"
    storage_class = ArticleIdsStorage
    keep_archive = 0  # a reload can come from the dump folder

    __metadata__ = {
        "src_meta": {
            "url": "https://ftp.ncbi.nlm.nih.gov/pub/pmc/",
            "description": "NCBI's list of PMC articles with their PMIDs",
        }
    }

    def load_data(self, data_folder):
        yield from load_pmcid_ids(os.path.join(data_folder, NCBI_FILE))
