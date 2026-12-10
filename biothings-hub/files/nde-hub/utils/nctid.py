"""measurementTechnique derived from a clinical trial's study design.

Runs for records that carry an `nctid`. The trial's design (study type,
intervention model, allocation, masking) is looked up on clinicaltrials.gov and
matched against the curated NCIT mapping CSV, which yields up to three NCIT
terms per design. The CSV is curated in the "NCT combo mappings" Google Sheet and
refreshed from it before each upload when the hub is configured for it
(`drive_lookups.py`).

Designs are fetched a few hundred trials per request and cached
(`cache.Cache`). A cached design is refetched once it is 30 days old,
since a trial's design can be amended while it is still recruiting; if
clinicaltrials.gov cannot answer, the stale design is used instead.
"""

import re
from functools import cache
from itertools import batched

import pandas as pd
from config import logger

from .cache import Cache
from .common import as_list, ols_label, request_json

CSV_FILE = "/nvme/nde-hub/standardizers/nctid_lookup/nctid.csv"

STUDIES_URL = "https://clinicaltrials.gov/api/v2/studies"

# The IDs travel in the query string: 500 is ~7 KB, and 1,000 is rejected as too long.
_REQUEST_SIZE = 400
# One malformed ID fails the whole request, so only well-formed ones are sent.
_NCT_ID = re.compile(r"NCT\d{8}")

_DESIGN_COLUMNS = ["studytype", "studymodel", "designmodel", "designmethod"]
_IRI_COLUMNS = ["IRI", "IRI.1", "IRI.2"]

# nctid -> the trial's designModule
DESIGNS = Cache("trial_designs", normalize=False, max_age=30 * 86400)


def lookup_file(source=None):
    return CSV_FILE


def reset_caches():
    """Re-read the mapping CSV on the next upload."""
    load_mapping.cache_clear()


@cache
def load_mapping():
    """Load the design -> NCIT mapping, upper-cased for matching."""
    df = pd.read_csv(CSV_FILE)
    for column in _DESIGN_COLUMNS:
        df[column] = df[column].str.upper()
    logger.info("Loaded NCT mapping CSV from %s with %s rows", CSV_FILE, len(df))
    return df


def nct_ids(value):
    """The well-formed NCT IDs in a record's `nctid`, upper-cased."""
    ids = []
    for item in as_list(value):
        nctid = str(item).strip().upper()
        if _NCT_ID.fullmatch(nctid):
            ids.append(nctid)
        else:
            logger.warning("Skipping malformed NCT ID %r", item)
    return ids


def _fetch_designs(nctids):
    """{nctid: designModule} for up to `_REQUEST_SIZE` trials, in one request.

    Trials clinicaltrials.gov does not know are simply absent from the answer.
    """
    params = {"filter.ids": ",".join(nctids), "fields": "NCTId,DesignModule", "pageSize": len(nctids)}
    designs = {}
    for study in request_json("GET", STUDIES_URL, params=params).get("studies", []):
        protocol = study.get("protocolSection", {})
        if nctid := protocol.get("identificationModule", {}).get("nctId"):
            designs[nctid.upper()] = protocol.get("designModule", {})
    return designs


def trial_designs(nctids):
    """{nctid: designModule} for `nctids`, from the cache or clinicaltrials.gov."""
    nctids = set(nctids)
    designs = DESIGNS.get_many(nctids)

    to_fetch = sorted(nctids - designs.keys())
    fetched = {}
    failed = set()
    for chunk in batched(to_fetch, _REQUEST_SIZE):
        try:
            fetched.update(_fetch_designs(chunk))
        except Exception as e:
            failed.update(chunk)
            logger.error("Could not fetch %s trial designs from clinicaltrials.gov: %s", len(chunk), e)
    DESIGNS.put_many(fetched)
    designs.update(fetched)

    unanswered = set(to_fetch) - fetched.keys()
    stale = DESIGNS.get_many(unanswered, any_age=True)
    designs.update(stale)

    logger.info(
        "NCT trial designs: trials=%s cache_hits=%s fetched=%s requests=%s not_found=%s failed=%s stale_used=%s",
        len(nctids),
        len(nctids) - len(to_fetch),
        len(fetched),
        -(-len(to_fetch) // _REQUEST_SIZE),
        len(unanswered - failed),
        len(failed),
        len(stale),
    )
    return designs


def design_key(design_module):
    """(study_type, intervention_model, allocation, design_method) of a trial's designModule."""
    design_info = design_module.get("designInfo", {})
    return (
        design_module.get("studyType", "").upper(),
        design_info.get("interventionModel", "").upper(),
        design_info.get("allocation", "").upper(),
        design_info.get("maskingInfo", {}).get("masking", "NONE").upper() or "NONE",
    )


def get_measurement_technique(design, mapping_df):
    """Return the NCIT measurementTechnique terms curated for a trial design."""
    study_type, intervention_model, allocation, design_method = design
    filtered = mapping_df[
        (mapping_df["studytype"] == study_type)
        & (mapping_df["studymodel"] == intervention_model)
        & (mapping_df["designmodel"] == allocation)
        & (mapping_df["designmethod"] == design_method)
    ]
    if filtered.empty:
        logger.debug("No mapping found for design: %s", design)
        return []

    row = filtered.iloc[0]
    measurement_techniques = []
    for column in _IRI_COLUMNS:
        iri = row.get(column, "NONE")
        if pd.isna(iri) or str(iri).upper() == "NONE":
            continue
        measurement_techniques.append(
            {
                "@type": "DefinedTerm",
                "identifier": iri.split("_")[-1],
                "inDefinedTermSet": "NCIT",
                "isCurated": False,
                "fromNCT": True,
                "name": ols_label(iri) or f"NCIT Term {iri.split('_')[-1]}",
                "url": iri,
            }
        )
    logger.debug("Found %s measurementTechnique entries for design: %s", len(measurement_techniques), design)
    return measurement_techniques


def _is_present(technique, entries):
    """True when entries already hold technique, by URL or case-insensitive name."""
    name = technique["name"].lower().strip()
    return any(
        isinstance(entry, dict)
        and (entry.get("url") == technique["url"] or (entry.get("name") or "").lower().strip() == name)
        for entry in entries
    )


def add_nct_measurement_techniques(docs, source=None):
    """Add design-derived measurementTechnique to every record with an nctid.

    Design terms are appended to the record's own measurementTechnique, skipping
    any already present. `docs` is one pipeline batch; every trial in it is
    looked up at once.
    """
    docs = list(docs)
    mapping_df = load_mapping()
    ids_per_doc = [nct_ids(doc.get("nctid")) for doc in docs]
    designs = trial_designs(nctid for ids in ids_per_doc for nctid in ids)

    techniques_by_design = {}
    added = 0
    for doc, ids in zip(docs, ids_per_doc):
        techniques = []
        for nctid in ids:
            if (design := designs.get(nctid)) is None:
                logger.debug("No trial design for NCT ID %s in %s", nctid, doc.get("_id"))
                continue
            key = design_key(design)
            if key not in techniques_by_design:
                techniques_by_design[key] = get_measurement_technique(key, mapping_df)
            techniques += [t for t in techniques_by_design[key] if t not in techniques]
        current = as_list(doc.get("measurementTechnique"))
        new = [technique for technique in techniques if not _is_present(technique, current)]
        if new:
            # Each record gets its own copies, so a later stage editing one cannot touch another.
            doc["measurementTechnique"] = current + [dict(technique) for technique in new]
            added += 1

    logger.info("MeasurementTechnique added to %s documents from NCT trial designs", added)
    return docs
