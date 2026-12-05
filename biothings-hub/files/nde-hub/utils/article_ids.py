"""PMIDs and PMCIDs of articles, from the collections the `article_ids` source uploads.

`article_ids_doi` maps a DOI to its PMID and PMCID (Europe PMC's mapping), and
`article_ids_pmcid` maps a PMCID to its PMID (NCBI's PMC list). An id listed with
several different PMIDs has `pmid` null and `pmids` set, and is left unresolved.
"""

import re

from . import lookups

DOI_COLLECTION = "article_ids_doi"
PMCID_COLLECTION = "article_ids_pmcid"
# Seconds to wait for a collection that a re-upload is replacing.
_WAIT = 10
_DOI_PREFIX = re.compile(r"^(?:doi:\s*|https?://(?:dx\.)?doi\.org/)", re.IGNORECASE)


def normalize_doi(value):
    """`value` casefolded, without a `doi:` or doi.org prefix; None if empty."""
    if not isinstance(value, str):
        return None
    return _DOI_PREFIX.sub("", value.strip()).casefold() or None


def _find(name, ids, fields):
    if not lookups.ready(name, wait=_WAIT):
        raise RuntimeError(f"Lookup collection {name} is not loaded; dump and upload the article_ids source")
    return [doc for doc in lookups.find_in(name, "_id", ids, fields) if doc.get("pmid")]


def ids_for_dois(dois):
    """{doi: {"pmid", "pmcid"}} for the normalized `dois` mapped to one PMID."""
    if not (dois := sorted(set(dois))):
        return {}
    return {
        doc["_id"]: {"pmid": doc["pmid"], "pmcid": doc.get("pmcid")}
        for doc in _find(DOI_COLLECTION, dois, ["pmid", "pmcid"])
    }


def pmids_for_pmcids(pmcids):
    """{pmcid: pmid} for the `pmcids` mapped to one PMID."""
    if not (pmcids := sorted(set(pmcids))):
        return {}
    return {doc["_id"]: doc["pmid"] for doc in _find(PMCID_COLLECTION, pmcids, ["pmid"])}
