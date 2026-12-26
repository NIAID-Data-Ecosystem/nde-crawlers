#!/usr/bin/env python3
"""
NCBI Virus DataCollection crawler for the NIAID Data Ecosystem.

The crawler reads NCBI Datasets Virus data reports and emits tab-specific
DataCollections per viral species for the Nucleotide, Protein, and NCBI Virus
Assembly result tabs. Reports of the taxa below a species (strains, serotypes,
isolates) count toward that species.

Data source
-----------
Virus reports are retrieved from:
    https://api.ncbi.nlm.nih.gov/datasets/v2/virus/taxon/{taxon}/dataset_report

The all-virus root taxon can be too large for a single report query, so the
default production path discovers the immediate child taxa under Viruses
(taxon 10239) and streams each child query separately.

A report gives its virus lineage without ranks, so the species-rank taxa are
listed from:
    https://api.ncbi.nlm.nih.gov/datasets/v2/taxonomy/taxon/10239/related_ids
"""

from __future__ import annotations

import copy
import datetime as dt
import hashlib
import json
import logging
import os
import re
import sqlite3
import time
import urllib.error
import urllib.parse
import urllib.request
from collections import Counter
from typing import Any, Iterable, Iterator, Optional

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s",
    level=logging.INFO,
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("nde-logger")

# ---------------------------------------------------------------------------
# API configuration
# ---------------------------------------------------------------------------

API_BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2"
VIRUS_VARIATION_SEARCH_URL = "https://www.ncbi.nlm.nih.gov/genomes/VirusVariation/vvsearch2/"
ROOT_VIRUS_TAXON = "10239"
USER_AGENT = "nde-ncbi-virus-crawler/0.1"
MAX_RETRIES = int(os.environ.get("NCBI_VIRUS_MAX_RETRIES", "4"))
RETRY_BACKOFF = int(os.environ.get("NCBI_VIRUS_RETRY_BACKOFF", "10"))
# NCBI answers 429 to every client when its virus service is overloaded, and that has
# lasted more than two hours, so a 429 is asked again for about six hours before the
# crawl gives up
RATE_LIMIT_RETRIES = int(os.environ.get("NCBI_VIRUS_RATE_LIMIT_RETRIES", "90"))
MAX_RETRY_WAIT = int(os.environ.get("NCBI_VIRUS_MAX_RETRY_WAIT", "300"))
RETRYABLE_HTTP_STATUS_CODES = {429, 500, 502, 503, 504}
ADAPTIVE_PAGE_HTTP_STATUS_CODES = {500, 502, 503, 504}

# Current top-level children under Viruses, used only if taxonomy discovery
# fails. These values are intentionally broad seeds; output records are still
# grouped by the species in each report's virus lineage.
FALLBACK_SEED_TAXA = [
    "2840022",  # Adnaviria
    "2731341",  # Duplodnaviria
    "3700708",  # Efunaviria
    "2731342",  # Floreoviria
    "3700715",  # Pleomoviria
    "2559587",  # Riboviria
    "2842242",  # Ribozyviria
    "3412574",  # Singelaviria
    "2732004",  # Varidnaviria
    "3700717",  # Volvereviria
    "3700676",  # Basaltiviridae
    "3700688",  # Lomiviridae
    "3700703",  # Xigoviridae
    "3700704",  # Yamazakiviridae
    "3403061",  # Viruses incertae sedis
    "186616",  # environmental samples
    "12333",  # unclassified bacterial viruses
    "12429",  # unclassified viruses
]

PAGE_SIZE = int(os.environ.get("NCBI_VIRUS_PAGE_SIZE", "1000"))
MIN_PAGE_SIZE = int(os.environ.get("NCBI_VIRUS_MIN_PAGE_SIZE", "100"))
MAX_PAGES_PER_SEED = int(os.environ.get("NCBI_VIRUS_MAX_PAGES_PER_SEED", "0"))
MAX_RECORDS_PER_SEED = int(os.environ.get("NCBI_VIRUS_MAX_RECORDS_PER_SEED", "0"))
MAX_SEED_TAXA = int(os.environ.get("NCBI_VIRUS_MAX_SEED_TAXA", "0"))
MAX_EXAMPLES = int(os.environ.get("NCBI_VIRUS_MAX_EXAMPLES", "5"))
MAX_AGGREGATE_VALUES = int(os.environ.get("NCBI_VIRUS_MAX_AGGREGATE_VALUES", "50"))
TAB_COUNT_FACET_LIMIT = int(os.environ.get("NCBI_VIRUS_TAB_COUNT_FACET_LIMIT", "100000"))
# The share of the reports read that may have no species to count toward. Reports identified only
# to a genus or higher taxon are about 0.03%; far more means the species list or the lineages broke.
MAX_WITHOUT_SPECIES = float(os.environ.get("NCBI_VIRUS_MAX_WITHOUT_SPECIES", "0.01"))
REQUEST_DELAY = float(os.environ.get("NCBI_VIRUS_REQUEST_DELAY", "0.34"))
NCBI_API_KEY = os.environ.get("NCBI_API_KEY")
DEDUP_ACCESSIONS = os.environ.get("NCBI_VIRUS_DEDUP_ACCESSIONS", "").lower() in {"1", "true", "yes"}
USE_SQL_CACHE = os.environ.get("NCBI_VIRUS_USE_SQL_CACHE", "true").lower() in {"1", "true", "yes"}
FETCH_TAB_COUNTS = os.environ.get("NCBI_VIRUS_FETCH_TAB_COUNTS", "true").lower() in {"1", "true", "yes"}
RESUME_INCOMPLETE_CACHE = os.environ.get("NCBI_VIRUS_RESUME_INCOMPLETE_CACHE", "true").lower() in {
    "1",
    "true",
    "yes",
}
CACHE_EXPIRE_DAYS = int(os.environ.get("NCBI_VIRUS_CACHE_EXPIRE_DAYS", "30"))
CACHE_DIR = os.environ.get("NCBI_VIRUS_CACHE_DIR", "/cache/ncbi_virus")
CACHE_DB = os.environ.get("NCBI_VIRUS_CACHE_DB", "ncbi_virus.db")
# 3: aggregates are kept per species. Rows cached per exact taxon would replay as collections
# at every rank, and their reports cannot be regrouped.
CACHE_SCHEMA_VERSION = "3"
CACHE_TAXONOMY_HINT_VERSION = "1"

# ---------------------------------------------------------------------------
# Static metadata from the approved mapping sheet
# ---------------------------------------------------------------------------

SOURCE_NAME = "NCBI Virus"
SOURCE_URL = "https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/"
SOURCE_DESCRIPTION = (
    "Integrative resource for retrieval, display, and analysis of curated "
    "viral sequences and large sequence datasets."
)
SOURCE_CATALOG_RECORD = (
    "https://data.niaid.nih.gov/resources?id=dde_b3bb013bc893ca80"
)
LICENSE = "http://opendefinition.org/licenses/odc-odbl/"
USAGE_INFO = {"@type": "CreativeWork", "url": "https://www.ncbi.nlm.nih.gov/labs/virus/vssi/docs/help/"}

NCBI_VIRUS_COLLECTIONS = (
    {
        "key": "nucleotide",
        "id_suffix": "nucleotide",
        "seq_type": "Nucleotide",
        "tab_label": "Nucleotide tab",
        "name_template": "{organism_name} nucleotide sequence records at NCBI Virus",
        "description_template": "Viral nucleotide sequence records for {organism_name} available through NCBI Virus.",
        "unit_text": "Viral nucleotide sequences",
        "about": [
            {
                "@type": "DefinedTerm",
                "name": "MolecularSequence",
                "displayName": "Molecular Sequence",
                "url": "http://purl.obolibrary.org/obo/NCIT_C164396",
                "description": (
                    "Nucleotide sequence in this case. For schema, consider "
                    "SequenceAnnotation https://bioschemas.org/types/SequenceAnnotation/"
                ),
                "identifier": "NCIT_C164396",
                "inDefinedTermSet": "NCIT",
            }
        ],
        "example_about": [
            {
                "@type": "DefinedTerm",
                "name": "Nucleotide Sequence",
                "displayName": "Nucleotide Sequence",
                "url": "http://purl.obolibrary.org/obo/NCIT_C45374",
                "description": "The sequence of nucleotide residues along an RNA or DNA chain.",
                "identifier": "NCIT_C45374",
                "inDefinedTermSet": "NCIT",
            }
        ],
        "variable_measured": [{"@type": "DefinedTerm", "name": "Viral nucleotide sequence"}],
        "include_nucleotide_examples": True,
        "include_nucleotide_parts": True,
    },
    {
        "key": "protein",
        "id_suffix": "protein",
        "seq_type": "Protein",
        "tab_label": "Protein tab",
        "name_template": "{organism_name} protein sequence records at NCBI Virus",
        "description_template": "Viral protein sequence records for {organism_name} available through NCBI Virus.",
        "unit_text": "Viral protein sequences",
        "about": [
            {
                "@type": "DefinedTerm",
                "name": "Protein",
                "displayName": "Protein",
                "url": "http://purl.obolibrary.org/obo/NCIT_C17021",
                "description": "For schema, consider https://schema.org/Protein",
                "identifier": "NCIT_C17021",
                "inDefinedTermSet": "NCIT",
            }
        ],
        "example_about": [
            {
                "@type": "DefinedTerm",
                "name": "Amino Acid Sequence",
                "displayName": "Protein Sequence",
                "url": "http://purl.obolibrary.org/obo/NCIT_C13187",
                "identifier": "NCIT_C13187",
                "inDefinedTermSet": "NCIT",
            }
        ],
        "variable_measured": [{"@type": "DefinedTerm", "name": "Protein annotation"}],
        "include_nucleotide_examples": False,
        "include_nucleotide_parts": False,
    },
    {
        "key": "assembly",
        "id_suffix": "assembly",
        "seq_type": "Genome",
        "tab_label": "NCBI Virus Assembly tab",
        "name_template": "{organism_name} genome assembly records at NCBI Virus",
        "description_template": "Viral genome assembly records for {organism_name} available through NCBI Virus.",
        "unit_text": "Viral genome assemblies",
        "about": [
            {
                "@type": "DefinedTerm",
                "name": "Genome",
                "displayName": "Genome",
                "url": "http://purl.obolibrary.org/obo/NCIT_C16629",
                "description": "Subclass of BioChemEntity",
                "identifier": "NCIT_C16629",
                "inDefinedTermSet": "NCIT",
            }
        ],
        "example_about": [
            {
                "@type": "DefinedTerm",
                "name": "Genome Assembly Sequence",
                "displayName": "Genome Assembly Sequence",
                "url": "http://purl.obolibrary.org/obo/NCIT_C73517",
                "description": (
                    "An annotated assembly of genome sequences created by the "
                    "assimilation of data pieces from numerous sources."
                ),
                "identifier": "NCIT_C73517",
                "inDefinedTermSet": "NCIT",
            }
        ],
        "variable_measured": [{"@type": "DefinedTerm", "name": "Viral genome sequence"}],
        "include_nucleotide_examples": False,
        "include_nucleotide_parts": False,
    },
)

NCBI_VIRUS_COLLECTIONS_BY_KEY = {collection["key"]: collection for collection in NCBI_VIRUS_COLLECTIONS}
NUCLEOTIDE_COLLECTION = NCBI_VIRUS_COLLECTIONS_BY_KEY["nucleotide"]

TOPIC_CATEGORY = [
    {
        "@type": "DefinedTerm",
        "name": "Virology",
        "identifier": "topic_0781",
        "url": "http://edamontology.org/topic_0781",
        "inDefinedTermSet": "EDAM",
    },
    {
        "@type": "DefinedTerm",
        "name": "Genomics",
        "identifier": "topic_0622",
        "url": "http://edamontology.org/topic_0622",
        "inDefinedTermSet": "EDAM",
    },
    {
        "@type": "DefinedTerm",
        "name": "Infectious disease",
        "identifier": "topic_0804",
        "url": "http://edamontology.org/topic_0804",
        "inDefinedTermSet": "EDAM",
    },
]

MEASUREMENT_TECHNIQUE = [
    {
        "@type": "DefinedTerm",
        "name": "Genome sequencing",
    },
    {
        "@type": "DefinedTerm",
        "name": "Nucleotide sequencing",
    },
]

ENCODING_FORMAT = [
    {"@type": "DefinedTerm", "name": "FASTA"},
    {"@type": "DefinedTerm", "name": "GenBank"},
    {"@type": "DefinedTerm", "name": "JSON Lines"},
    {"@type": "DefinedTerm", "name": "TSV"},
]

HOWTO_STEPS = [
    (
        "Step 1. Discover broad viral seed taxa from the NCBI Datasets "
        "taxonomy filtered_subtree endpoint under Viruses (taxon 10239)."
    ),
    (
        "Step 2. Use the NCBI Datasets Virus API to query records by each "
        "seed taxon, paginating dataset_report responses."
    ),
    (
        "Step 3. Group each source record under the species-rank taxon in "
        "its virus lineage, so records of strains, serotypes, isolates and "
        "other taxa below a species count toward that species. Species-rank "
        "taxa are listed from the NCBI Datasets taxonomy related_ids "
        "endpoint; records identified only to a genus or higher taxon are "
        "left out. Aggregate tab-specific counts, release/update dates, "
        "hosts, locations, samples, submitters, linked BioProjects/SRA "
        "accessions, and representative sequence records per species."
    ),
    (
        "Step 4. Fill in static source-level fields from the NCBI Virus "
        "resource catalog mapping, including access conditions, license, "
        "topicCategory, measurementTechnique, variableMeasured, usageInfo, "
        "and crawler provenance."
    ),
]

INVALID_VALUES = {
    "",
    "-",
    "?",
    "na",
    "n/a",
    "nan",
    "none",
    "not applicable",
    "not collected",
    "not determined",
    "not provided",
    "not recorded",
    "null",
    "unknown",
    "unspecified",
}

DATE_RE = re.compile(r"(?P<year>\d{4})(?:-(?P<month>\d{1,2})(?:-(?P<day>\d{1,2}))?)?")


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------


def _clean_string(value: Any) -> Optional[str]:
    if value is None:
        return None
    if isinstance(value, bool):
        return str(value).lower()
    text = str(value).strip()
    if not text or text.lower() in INVALID_VALUES:
        return None
    return re.sub(r"\s+", " ", text)


def _positive_int(value: Any) -> int:
    if value is None:
        return 0
    try:
        number = int(value)
    except (TypeError, ValueError):
        return 0
    return max(number, 0)


def _clean_enum(value: Any, prefix: str = "") -> Optional[str]:
    text = _clean_string(value)
    if not text:
        return None
    if prefix and text.startswith(prefix):
        text = text[len(prefix) :]
    return text.replace("_", " ").strip().title()


def _as_list(value: Any) -> list[Any]:
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def _type_person(person: dict[str, Any]) -> dict[str, Any]:
    """Type a submitter and the affiliation hanging off it."""
    person.setdefault("@type", "Person")
    affiliation = person.get("affiliation")
    if isinstance(affiliation, dict):
        affiliation.setdefault("@type", "Organization")
    elif isinstance(affiliation, list):
        for org in affiliation:
            if isinstance(org, dict):
                org.setdefault("@type", "Organization")
    return person


def _affiliation_from_value(value: Any) -> Optional[dict[str, Any]]:
    text = _clean_string(value)
    if not text:
        return None
    parts = [_clean_string(part) for part in text.split(",")]
    names = [part for part in parts if part]
    if len(names) > 1:
        return {"@type": "Organization", "name": names}
    return {"@type": "Organization", "name": text}


def _add_counter(counter: Counter[str], value: Any, limit: int = MAX_AGGREGATE_VALUES) -> None:
    text = _clean_string(value)
    if not text:
        return
    counter[text] += 1
    if len(counter) > limit * 2:
        for key, _count in counter.most_common()[limit:]:
            counter.pop(key, None)


def _counter_values(counter: Counter[str], limit: int = MAX_AGGREGATE_VALUES) -> list[str]:
    return [value for value, _count in counter.most_common(limit)]


def _add_limited_dict(
    target: dict[str, dict[str, Any]],
    key: Any,
    value: Optional[dict[str, Any]],
    limit: int = MAX_AGGREGATE_VALUES,
) -> None:
    text_key = _clean_string(key)
    if not text_key or not value or text_key in target or len(target) >= limit:
        return
    target[text_key] = value


def _dedupe(items: Iterable[Any]) -> list[Any]:
    seen: set[str] = set()
    result = []
    for item in items:
        key = json.dumps(item, sort_keys=True) if isinstance(item, (dict, list)) else str(item)
        if key in seen:
            continue
        seen.add(key)
        result.append(item)
    return result


def _make_property(name: str, value: Any, property_id: Optional[str] = None) -> Optional[dict[str, Any]]:
    if isinstance(value, list):
        cleaned = [_clean_string(v) for v in value]
        value = [v for v in cleaned if v]
        if not value:
            return None
    elif isinstance(value, bool):
        value = value
    elif isinstance(value, (int, float)):
        value = value
    else:
        value = _clean_string(value)
        if not value:
            return None

    prop = {"@type": "PropertyValue", "name": name, "value": value}
    if property_id:
        prop["propertyID"] = property_id
    return prop


def _clean_taxonomy_id(tax_id: Any) -> Optional[str]:
    text = _clean_string(tax_id)
    if not text:
        return None

    if "/" in text:
        text = text.rstrip("/").split("/")[-1]
    if "*" in text:
        text = text.split("*")[-1]
    if ":" in text:
        text = text.split(":")[-1]
    return _clean_string(text)


def _taxonomy_hint(tax_id: Any = None, name: Any = None) -> Optional[dict[str, Any]]:
    clean_name = _clean_string(name)
    clean_id = _clean_taxonomy_id(tax_id)
    if not clean_name and not clean_id:
        return None

    # Feeds species / infectiousAgent, both validated as DefinedTerm.
    term: dict[str, Any] = {"@type": "DefinedTerm"}
    if clean_name:
        term["name"] = clean_name
    if clean_id:
        term["identifier"] = clean_id
    return term


def _cached_taxonomy_hint(term: dict[str, Any]) -> Optional[dict[str, Any]]:
    return _taxonomy_hint(term.get("identifier"), term.get("name"))


def _type_place(place: dict[str, Any]) -> dict[str, Any]:
    """Mark a place as where isolates were collected.

    The NDE schema (2026-11-18) records that as a spatialCoverage AdministrativeArea with
    locationType "collection"; it dropped Sample locationOfOrigin.
    """
    place["@type"] = "AdministrativeArea"
    place.setdefault("locationType", "collection")
    return place


def _place(name: Any, alternate_name: Any = None) -> Optional[dict[str, Any]]:
    clean_name = _clean_string(name)
    alt = _clean_string(alternate_name)
    if not clean_name and not alt:
        return None
    place: dict[str, Any] = _type_place({})
    if clean_name:
        place["name"] = clean_name
    if alt:
        place["alternateName"] = alt
    return place


def _ncbi_url(kind: str, identifier: str) -> str:
    return f"https://www.ncbi.nlm.nih.gov/{kind}/{urllib.parse.quote(identifier)}"


def _report_api_url(taxon: str, page_size: int = 1) -> str:
    params = urllib.parse.urlencode({"page_size": page_size})
    return f"{API_BASE}/virus/taxon/{urllib.parse.quote(str(taxon))}/dataset_report?{params}"


def _virus_search_url(taxon: str, name: str, seq_type: str = "Nucleotide") -> str:
    query_value = f"{name}, taxid:{taxon}"
    return (
        "https://www.ncbi.nlm.nih.gov/labs/virus/vssi/#/virus?"
        f"VirusLineage_ss={urllib.parse.quote(query_value)}&"
        f"SeqType_s={urllib.parse.quote(seq_type)}"
    )


def _parse_iso_date(value: Any) -> Optional[str]:
    text = _clean_string(value)
    if not text:
        return None
    try:
        if text.endswith("Z"):
            text = text[:-1] + "+00:00"
        return dt.datetime.fromisoformat(text).date().isoformat()
    except Exception:
        match = DATE_RE.search(text)
        if match:
            return _date_from_match(match)
    return None


def _date_from_match(match: re.Match[str]) -> str:
    year = int(match.group("year"))
    month = match.group("month")
    day = match.group("day")
    if month and day:
        return f"{year:04d}-{int(month):02d}-{int(day):02d}"
    if month:
        return f"{year:04d}-{int(month):02d}"
    return f"{year:04d}"


def _date_key(value: str, is_end: bool = False) -> tuple[int, int, int]:
    parts = value.split("-")
    year = int(parts[0])
    month = int(parts[1]) if len(parts) > 1 else (12 if is_end else 1)
    day = int(parts[2]) if len(parts) > 2 else (31 if is_end else 1)
    return year, month, day


def _collection_date_bounds(value: Any) -> tuple[Optional[str], Optional[str]]:
    text = _clean_string(value)
    if not text:
        return None, None

    pieces = [piece.strip() for piece in re.split(r"\s*/\s*|\s+to\s+", text, flags=re.I) if piece.strip()]
    if not pieces:
        pieces = [text]

    starts = []
    ends = []
    for piece in pieces:
        match = DATE_RE.search(piece)
        if not match:
            continue
        parsed = _date_from_match(match)
        starts.append(parsed)
        ends.append(parsed)

    if not starts:
        return None, None
    return starts[0], ends[-1]


# ---------------------------------------------------------------------------
# API helpers
# ---------------------------------------------------------------------------


class NCBIHTTPError(RuntimeError):
    def __init__(self, status_code: int, url: str, body: str) -> None:
        self.status_code = status_code
        self.url = url
        self.body = body
        super().__init__(f"HTTP {status_code} for {url}: {body[:500]}")


def _fetch_json(path: str, params: Optional[dict[str, Any]] = None) -> Any:
    params = dict(params or {})
    if NCBI_API_KEY:
        params.setdefault("api_key", NCBI_API_KEY)

    if path.startswith("http"):
        url = path
    else:
        url = f"{API_BASE}{path}"

    if params:
        separator = "&" if "?" in url else "?"
        url = f"{url}{separator}{urllib.parse.urlencode(params, doseq=True)}"

    last_error: Optional[Exception] = None
    last_attempt = max(MAX_RETRIES, RATE_LIMIT_RETRIES)
    # Failures in a row that were not a 429. A 429 blames the service and not this
    # request, so it starts the count again: one server error or timeout in the middle
    # of a long wait does not end the request.
    other_failures = 0
    for attempt in range(1, last_attempt + 1):
        try:
            req = urllib.request.Request(
                url,
                headers={
                    "Accept": "application/json",
                    "User-Agent": USER_AGENT,
                },
            )
            with urllib.request.urlopen(req, timeout=180) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            body = exc.read().decode("utf-8", "replace")
            last_error = NCBIHTTPError(exc.code, url, body)
            if exc.code == 429:
                other_failures = 0
                tries, retries = attempt, RATE_LIMIT_RETRIES
            else:
                other_failures += 1
                tries, retries = other_failures, MAX_RETRIES
            if exc.code not in RETRYABLE_HTTP_STATUS_CODES or tries >= retries or attempt >= last_attempt:
                raise last_error
            reason = f"HTTP {exc.code}"
        except Exception as exc:
            last_error = exc
            other_failures += 1
            tries, retries = other_failures, MAX_RETRIES
            if tries >= retries or attempt >= last_attempt:
                raise
            reason = type(exc).__name__

        sleep_for = min(RETRY_BACKOFF * attempt, MAX_RETRY_WAIT)
        logger.warning("Request failed on attempt %s/%s (%s); sleeping %ss", tries, retries, reason, sleep_for)
        time.sleep(sleep_for)

    raise RuntimeError(f"Failed to fetch {url}") from last_error


def _default_report_page_size() -> int:
    return max(1, min(PAGE_SIZE, 1000))


def _minimum_report_page_size() -> int:
    return max(1, min(MIN_PAGE_SIZE, _default_report_page_size()))


def _reduced_report_page_size(page_size: int) -> Optional[int]:
    minimum = _minimum_report_page_size()
    if page_size <= minimum:
        return None
    return max(minimum, page_size // 2)


def _can_retry_with_smaller_page(exc: NCBIHTTPError, page_size: int) -> bool:
    return exc.status_code in ADAPTIVE_PAGE_HTTP_STATUS_CODES and _reduced_report_page_size(page_size) is not None


def _sleep_between_requests() -> None:
    if REQUEST_DELAY > 0:
        time.sleep(REQUEST_DELAY)


def _configured_taxa() -> list[str]:
    taxa: list[str] = []

    taxa_file = os.environ.get("NCBI_VIRUS_TAXA_FILE")
    if taxa_file:
        try:
            with open(taxa_file, encoding="utf-8") as fh:
                for line in fh:
                    taxa.extend(part.strip() for part in line.split(","))
        except FileNotFoundError:
            logger.warning("Configured NCBI_VIRUS_TAXA_FILE does not exist: %s", taxa_file)

    taxa_env = os.environ.get("NCBI_VIRUS_TAXA")
    if taxa_env:
        taxa.extend(part.strip() for part in taxa_env.split(","))

    cleaned = []
    for taxon in taxa:
        clean = _clean_string(taxon)
        if clean:
            cleaned.append(clean)
    return _dedupe(cleaned)


def _discover_seed_taxa() -> list[str]:
    configured = _configured_taxa()
    if configured:
        logger.info("Using %d configured NCBI Virus seed taxa", len(configured))
        return configured[:MAX_SEED_TAXA] if MAX_SEED_TAXA else configured

    root_taxon = os.environ.get("NCBI_VIRUS_ROOT_TAXON", ROOT_VIRUS_TAXON)
    try:
        data = _fetch_json(
            f"/taxonomy/taxon/{urllib.parse.quote(str(root_taxon))}/filtered_subtree",
            {"levels": 2},
        )
        edges = data.get("edges") or {}
        root = edges.get(str(root_taxon)) or {}
        taxa = [str(tax_id) for tax_id in root.get("visible_children") or []]
        taxa = [taxon for taxon in taxa if taxon != str(root_taxon)]
        if taxa:
            logger.info("Discovered %d NCBI Virus seed taxa under %s", len(taxa), root_taxon)
            return taxa[:MAX_SEED_TAXA] if MAX_SEED_TAXA else taxa
    except Exception as exc:
        logger.warning("Failed to discover NCBI Virus seed taxa: %s", exc)

    logger.warning("Using fallback NCBI Virus seed taxa")
    return FALLBACK_SEED_TAXA[:MAX_SEED_TAXA] if MAX_SEED_TAXA else FALLBACK_SEED_TAXA


def _fetch_species_ids() -> set[str]:
    """The tax IDs of every species-rank taxon under Viruses.

    Listed for the whole tree, not per seed: a report's lineage can lag NCBI
    Taxonomy and place it under a seed that the taxonomy no longer has.
    """
    species_ids: set[str] = set()
    page_token: Optional[str] = None
    while True:
        # The endpoint serves at most 1,000 IDs a page
        params: dict[str, Any] = {"include_subtree": "true", "ranks": "SPECIES", "page_size": 1000}
        if page_token:
            params["page_token"] = page_token
        data = _fetch_json(f"/taxonomy/taxon/{ROOT_VIRUS_TAXON}/related_ids", params)
        tax_ids = data.get("tax_ids") or []
        species_ids.update(str(tax_id) for tax_id in tax_ids)
        page_token = data.get("next_page_token")
        if not tax_ids or not page_token:
            break
        _sleep_between_requests()

    # Without the list every report would be left out, and only after the whole crawl
    if not species_ids:
        raise RuntimeError("NCBI Datasets listed no species-rank taxa under Viruses")
    logger.info("Listed %d species-rank taxa under Viruses", len(species_ids))
    return species_ids


def _fetch_report_page(
    taxon: str,
    page_token: Optional[str] = None,
    page_size: Optional[int] = None,
) -> dict[str, Any]:
    params: dict[str, Any] = {"page_size": page_size or _default_report_page_size()}
    if page_token:
        params["page_token"] = page_token
    return _fetch_json(f"/virus/taxon/{urllib.parse.quote(str(taxon))}/dataset_report", params)


def _fetch_reports_for_seed(taxon: str) -> Iterator[dict[str, Any]]:
    page_token: Optional[str] = None
    page_count = 0
    record_count = 0
    page_size = _default_report_page_size()

    while True:
        logger.info(
            "Fetching NCBI Virus reports for taxon %s page %s page_size=%s",
            taxon,
            page_count + 1,
            page_size,
        )
        try:
            data = _fetch_report_page(taxon, page_token, page_size=page_size)
        except NCBIHTTPError as exc:
            reduced_page_size = _reduced_report_page_size(page_size)
            if not _can_retry_with_smaller_page(exc, page_size) or reduced_page_size is None:
                raise
            logger.warning(
                "NCBI Virus request failed after retries for taxon %s page %s; reducing page_size from %s to %s",
                taxon,
                page_count + 1,
                page_size,
                reduced_page_size,
            )
            page_size = reduced_page_size
            continue
        reports = data.get("reports") or []
        total = data.get("total_count")
        if page_count == 0:
            logger.info("Taxon %s report total_count: %s", taxon, total)

        if not reports:
            break

        for report in reports:
            yield report
            record_count += 1
            if MAX_RECORDS_PER_SEED and record_count >= MAX_RECORDS_PER_SEED:
                logger.info("Reached NCBI_VIRUS_MAX_RECORDS_PER_SEED=%s for %s", MAX_RECORDS_PER_SEED, taxon)
                return

        page_count += 1
        if MAX_PAGES_PER_SEED and page_count >= MAX_PAGES_PER_SEED:
            logger.info("Reached NCBI_VIRUS_MAX_PAGES_PER_SEED=%s for %s", MAX_PAGES_PER_SEED, taxon)
            return

        page_token = data.get("next_page_token") or data.get("nextPageToken")
        if not page_token:
            break
        _sleep_between_requests()


def _facet_pairs_to_counts(values: Any) -> dict[str, int]:
    if not isinstance(values, list):
        return {}

    counts: dict[str, int] = {}
    for index in range(0, len(values) - 1, 2):
        tax_id = _clean_string(values[index])
        count = _positive_int(values[index + 1])
        if tax_id and count:
            counts[tax_id] = count
    return counts


def _fetch_tab_counts_for_seed(taxon: str, seq_type: str) -> dict[str, int]:
    if not FETCH_TAB_COUNTS:
        return {}

    # Counted by the species NCBI Virus gives each record, so a count takes in the
    # taxa below the species, as the tab does when it is filtered to that species.
    params = {
        "wt": "json",
        "q": f"SeqType_s:{seq_type}",
        "rows": 0,
        "facet": "true",
        "facet.field": "VirusSpeciesId_i",
        "facet.limit": TAB_COUNT_FACET_LIMIT,
        "facet.mincount": 1,
        "fq": f"VirusLineageId_ss:{taxon}",
    }

    try:
        data = _fetch_json(VIRUS_VARIATION_SEARCH_URL, params)
    except Exception as exc:
        logger.warning("Failed to fetch NCBI Virus %s tab counts for taxon %s: %s", seq_type, taxon, exc)
        return {}

    error = data.get("error") if isinstance(data, dict) else None
    if error:
        logger.warning("Failed to fetch NCBI Virus %s tab counts for taxon %s: %s", seq_type, taxon, error)
        return {}

    facet_values = ((data.get("facet_counts") or {}).get("facet_fields") or {}).get("VirusSpeciesId_i")
    counts = _facet_pairs_to_counts(facet_values)
    if len(counts) >= TAB_COUNT_FACET_LIMIT:
        logger.warning(
            "NCBI Virus %s tab count facets reached NCBI_VIRUS_TAB_COUNT_FACET_LIMIT=%s for taxon %s",
            seq_type,
            TAB_COUNT_FACET_LIMIT,
            taxon,
        )
    return counts


# ---------------------------------------------------------------------------
# Report-to-schema helpers
# ---------------------------------------------------------------------------


def _biosample_accession(report: dict[str, Any]) -> Optional[str]:
    value = report.get("biosample") or report.get("bio_sample")
    if isinstance(value, dict):
        for key in ("accession", "accession_version", "identifier"):
            text = _clean_string(value.get(key))
            if text:
                return text
        return None
    return _clean_string(value)


def _source_database(report: dict[str, Any]) -> Optional[str]:
    return _clean_string(report.get("source_database"))


def _report_accession(report: dict[str, Any]) -> Optional[str]:
    return _clean_string(report.get("accession") or (report.get("nucleotide") or {}).get("accession_version"))


def _lineage_text(lineage: Any) -> Optional[str]:
    pieces = []
    for node in _as_list(lineage):
        if not isinstance(node, dict):
            continue
        name = _clean_string(node.get("name"))
        tax_id = _clean_string(node.get("tax_id"))
        if name and tax_id:
            pieces.append(f"{name} (taxonomy:{tax_id})")
        elif name:
            pieces.append(name)
    return " > ".join(pieces) if pieces else None


def _species_node(lineage: Any, species_ids: set[str]) -> Optional[dict[str, Any]]:
    """The species-rank node of a virus lineage, which runs from Viruses down to the report's taxon.

    None when the report is identified only to a genus or higher taxon. The
    deepest species counts: a lineage that lags NCBI Taxonomy can still list
    the former species above a taxon that has since become a species itself.
    """
    for node in reversed(_as_list(lineage)):
        if isinstance(node, dict) and _clean_string(node.get("tax_id")) in species_ids:
            return node
    return None


def _sample_location(report: dict[str, Any]) -> list[dict[str, Any]]:
    location = report.get("location") or {}
    places = []
    geo = _place(location.get("geographic_location"))
    region = _place(location.get("geographic_region"))
    state = _place(location.get("geographic_location"), location.get("usa_state"))
    for place in (state if state and location.get("usa_state") else geo, region):
        if place:
            places.append(place)
    return _dedupe(places)


def _sample_associated_genotype(report: dict[str, Any]) -> list[str]:
    values = []
    host = report.get("host") or {}
    names = host.get("infraspecific_names") or {}
    for label, key in (
        ("Breed", "breed"),
        ("Cultivar", "cultivar"),
        ("Ecotype", "ecotype"),
        ("Strain", "strain"),
    ):
        text = _clean_string(names.get(key))
        if text:
            values.append(f"{label}: {text}")
    return values


def _sample_from_report(report: dict[str, Any]) -> Optional[dict[str, Any]]:
    sample: dict[str, Any] = {"@type": "Sample"}

    isolate = report.get("isolate") or {}
    isolate_name = _clean_string(isolate.get("name"))
    if isolate_name:
        sample["name"] = isolate_name

    biosample = _biosample_accession(report)
    if biosample:
        sample["identifier"] = biosample
        sample["url"] = _ncbi_url("biosample", biosample)

    sample_types = []
    isolate_source = _clean_string(isolate.get("source"))
    mol_type = _clean_string(report.get("mol_type"))
    if isolate_source:
        sample_types.append({"@type": "DefinedTerm", "name": isolate_source})
    if mol_type:
        sample_types.append({"@type": "DefinedTerm", "name": mol_type})
    if sample_types:
        sample["sampleType"] = _dedupe(sample_types)

    collection_date = _clean_string(isolate.get("collection_date"))
    if collection_date:
        sample["dateCollected"] = collection_date
        start, end = _collection_date_bounds(collection_date)
        if start or end:
            sample["temporalCoverage"] = {
                "@type": "TemporalInterval",
                "temporalType": "sample collection",
            }
            if start:
                sample["temporalCoverage"]["startDate"] = start
            if end:
                sample["temporalCoverage"]["endDate"] = end

    places = _sample_location(report)
    if places:
        sample["spatialCoverage"] = places

    host_names = (report.get("host") or {}).get("infraspecific_names") or {}
    sex = _clean_string(host_names.get("sex"))
    if sex:
        sample["sex"] = sex

    associated = _sample_associated_genotype(report)
    if associated:
        sample["associatedGenotype"] = associated

    host_isolate = _clean_string(host_names.get("isolate"))
    if host_isolate:
        sample["alternateName"] = host_isolate

    purpose = _clean_enum(report.get("purpose_of_sampling"), "PURPOSE_OF_SAMPLING_")
    if purpose and purpose != "Unknown":
        sample["experimentalPurpose"] = purpose

    lab_host = _clean_string(report.get("lab_host"))
    if lab_host:
        sample["cellType"] = {"@type": "DefinedTerm", "name": lab_host}
        sample["sampleProcess"] = f"Passaged in {lab_host}"

    return sample if len(sample) > 1 else None


def _example_work_from_report(
    report: dict[str, Any],
    collection: dict[str, Any] = NUCLEOTIDE_COLLECTION,
) -> Optional[dict[str, Any]]:
    accession = _report_accession(report)
    if not accession:
        return None

    nucleotide = report.get("nucleotide") or {}
    isolate = report.get("isolate") or {}
    virus = report.get("virus") or {}
    host = report.get("host") or {}
    submitter = report.get("submitter") or {}

    identifiers = [
        accession,
        _clean_string(nucleotide.get("accession_version")),
        _clean_string(nucleotide.get("sequence_hash")),
    ]
    identifiers = _dedupe([value for value in identifiers if value])

    example: dict[str, Any] = {
        "@type": "CreativeWork",
        "identifier": identifiers[0] if len(identifiers) == 1 else identifiers,
        "name": _clean_string(isolate.get("name")) or _clean_string(nucleotide.get("title")) or accession,
        "url": _ncbi_url("nuccore", accession),
        "about": copy.deepcopy(collection["example_about"]),
        "encodingFormat": copy.deepcopy(ENCODING_FORMAT),
    }

    source_db = _source_database(report)
    if source_db:
        example["isPartOf"] = {"@type": "DataCatalog", "name": source_db}

    additional = []
    for name, value in (
        ("Virus lineage", _lineage_text(virus.get("lineage"))),
        ("Host lineage", _lineage_text(host.get("lineage"))),
        ("Completeness", report.get("completeness")),
        ("Is annotated", report.get("is_annotated")),
        ("Sequence length", report.get("length")),
        ("Gene count", report.get("gene_count")),
        ("Protein count", report.get("protein_count")),
        ("Mature peptide count", report.get("mature_peptide_count")),
        ("Molecule type", report.get("mol_type")),
        ("Purpose of sampling", _clean_enum(report.get("purpose_of_sampling"), "PURPOSE_OF_SAMPLING_")),
        ("Lab host", report.get("lab_host")),
        ("Is lab host", report.get("is_lab_host")),
        ("Is vaccine strain", report.get("is_vaccine_strain")),
        ("Segment", report.get("segment")),
        ("Submitter country", submitter.get("country")),
        ("BioSample", _biosample_accession(report)),
    ):
        prop = _make_property(name, value)
        if prop:
            additional.append(prop)

    bioprojects = [_clean_string(v) for v in _as_list(report.get("bioprojects"))]
    bioprojects = [v for v in bioprojects if v]
    if bioprojects:
        prop = _make_property("BioProject accessions", bioprojects)
        if prop:
            additional.append(prop)

    sra_accessions = [_clean_string(v) for v in _as_list(report.get("sra_accessions"))]
    sra_accessions = [v for v in sra_accessions if v]
    if sra_accessions:
        prop = _make_property("SRA accessions", sra_accessions)
        if prop:
            additional.append(prop)

    if additional:
        example["additionalProperty"] = additional
    return example


# ---------------------------------------------------------------------------
# Aggregation
# ---------------------------------------------------------------------------


class TaxonAccumulator:
    COUNTER_FIELDS = (
        "virus_common_names",
        "virus_strains",
        "organism_names",
        "pangolin",
        "keywords",
        "source_databases",
        "completeness",
        "sample_sources",
        "mol_types",
        "purposes",
        "lab_hosts",
        "sample_sexes",
        "sample_genotypes",
        "sample_alternate_names",
        "bioprojects",
        "biosamples",
        "sra_accessions",
        "accessions",
    )
    DICT_FIELDS = (
        "hosts",
        "spatial_coverage",
        "authors",
    )
    LIST_FIELDS = (
        "example_works",
        "sample_examples",
    )
    SCALAR_FIELDS = (
        "tax_id",
        "record_count",
        "protein_record_count",
        "assembly_record_count",
        "virus_name",
        "earliest_release",
        "latest_update",
        "earliest_collection",
        "latest_collection",
    )

    def __init__(self, tax_id: str) -> None:
        self.tax_id = tax_id
        self.record_count = 0
        self.protein_record_count = 0
        self.assembly_record_count = 0
        self.virus_name: Optional[str] = None
        self.virus_common_names: Counter[str] = Counter()
        self.virus_strains: Counter[str] = Counter()
        # What the reports counted here call their virus, where that is not the species name
        self.organism_names: Counter[str] = Counter()
        self.pangolin: Counter[str] = Counter()
        self.keywords: Counter[str] = Counter()
        self.source_databases: Counter[str] = Counter()
        self.completeness: Counter[str] = Counter()
        self.hosts: dict[str, dict[str, Any]] = {}
        self.spatial_coverage: dict[str, dict[str, Any]] = {}
        self.sample_sources: Counter[str] = Counter()
        self.mol_types: Counter[str] = Counter()
        self.purposes: Counter[str] = Counter()
        self.lab_hosts: Counter[str] = Counter()
        self.sample_sexes: Counter[str] = Counter()
        self.sample_genotypes: Counter[str] = Counter()
        self.sample_alternate_names: Counter[str] = Counter()
        self.bioprojects: Counter[str] = Counter()
        self.biosamples: Counter[str] = Counter()
        self.sra_accessions: Counter[str] = Counter()
        self.accessions: Counter[str] = Counter()
        self.authors: dict[str, dict[str, Any]] = {}
        self.example_works: list[dict[str, Any]] = []
        self.sample_examples: list[dict[str, Any]] = []
        self.earliest_release: Optional[str] = None
        self.latest_update: Optional[str] = None
        self.earliest_collection: Optional[str] = None
        self.latest_collection: Optional[str] = None

    def to_cache_dict(self) -> dict[str, Any]:
        data = {field: getattr(self, field) for field in self.SCALAR_FIELDS}
        for field in self.COUNTER_FIELDS:
            data[field] = dict(getattr(self, field))
        for field in self.DICT_FIELDS:
            data[field] = getattr(self, field)
        for field in self.LIST_FIELDS:
            data[field] = getattr(self, field)
        return data

    @classmethod
    def from_cache_dict(cls, data: dict[str, Any]) -> "TaxonAccumulator":
        accumulator = cls(str(data["tax_id"]))
        accumulator.record_count = int(data.get("record_count") or 0)
        accumulator.protein_record_count = int(data.get("protein_record_count") or 0)
        accumulator.assembly_record_count = int(data.get("assembly_record_count") or 0)
        accumulator.virus_name = data.get("virus_name")
        accumulator.earliest_release = data.get("earliest_release")
        accumulator.latest_update = data.get("latest_update")
        accumulator.earliest_collection = data.get("earliest_collection")
        accumulator.latest_collection = data.get("latest_collection")

        for field in cls.COUNTER_FIELDS:
            setattr(accumulator, field, Counter(data.get(field) or {}))
        for field in cls.DICT_FIELDS:
            setattr(accumulator, field, data.get(field) or {})
        for field in cls.LIST_FIELDS:
            setattr(accumulator, field, data.get(field) or [])
        # The accumulator cache outlives the code that wrote it, so rows stored
        # before `_affiliation_from_value` and `_taxonomy_hint` typed their
        # output replay untyped and fail schema validation on upload. `hosts`
        # becomes `species`, `authors` becomes `author`.
        for person in accumulator.authors.values():
            if isinstance(person, dict):
                _type_person(person)
        for host in accumulator.hosts.values():
            if isinstance(host, dict):
                host.setdefault("@type", "DefinedTerm")
        # Rows stored before the 2026-11-18 schema hold untyped "Place"s, and their
        # example samples carry them as locationOfOrigin.
        for place in accumulator.spatial_coverage.values():
            if isinstance(place, dict):
                _type_place(place)
        for example in accumulator.sample_examples:
            if isinstance(example, dict) and "locationOfOrigin" in example:
                example["spatialCoverage"] = example.pop("locationOfOrigin")
            for place in _as_list(example.get("spatialCoverage") if isinstance(example, dict) else None):
                if isinstance(place, dict):
                    _type_place(place)
        return accumulator

    def add(self, report: dict[str, Any]) -> None:
        self.record_count += 1
        self.protein_record_count += _positive_int(report.get("protein_count"))

        virus = report.get("virus") or {}
        # The collection is named after the species. Keep the names its reports go by, so it
        # is still found by them: the taxa below the species (strain, serotype, a former
        # species) and the organism name, which can be an older name of the species itself.
        names = []
        below_species = False
        for node in _as_list(virus.get("lineage")):
            if not isinstance(node, dict):
                continue
            if below_species:
                names.append(_clean_string(node.get("name")))
            below_species = below_species or _clean_string(node.get("tax_id")) == self.tax_id
        names.append(_clean_string(virus.get("organism_name")))
        for name in _dedupe(names):
            if name != self.virus_name:
                _add_counter(self.organism_names, name)

        _add_counter(self.virus_common_names, virus.get("common_name"))
        _add_counter(self.keywords, virus.get("common_name"))
        _add_counter(self.pangolin, virus.get("pangolin_classification"))
        _add_counter(self.keywords, virus.get("pangolin_classification"))

        virus_names = virus.get("infraspecific_names") or {}
        _add_counter(self.virus_strains, virus_names.get("strain"))

        source_db = _source_database(report)
        _add_counter(self.source_databases, source_db)
        _add_counter(self.completeness, report.get("completeness"))

        accession = _report_accession(report)
        _add_counter(self.accessions, accession, limit=MAX_AGGREGATE_VALUES * 2)

        release = _parse_iso_date(report.get("release_date"))
        if release and (
            self.earliest_release is None
            or _date_key(release) < _date_key(self.earliest_release)
        ):
            self.earliest_release = release

        update = _parse_iso_date(report.get("update_date"))
        if update and (
            self.latest_update is None
            or _date_key(update, is_end=True) > _date_key(self.latest_update, is_end=True)
        ):
            self.latest_update = update

        isolate = report.get("isolate") or {}
        isolate_source = _clean_string(isolate.get("source"))
        _add_counter(self.sample_sources, isolate_source)
        collection_start, collection_end = _collection_date_bounds(isolate.get("collection_date"))
        if collection_start and (
            self.earliest_collection is None
            or _date_key(collection_start) < _date_key(self.earliest_collection)
        ):
            self.earliest_collection = collection_start
        if collection_end and (
            self.latest_collection is None
            or _date_key(collection_end, is_end=True) > _date_key(self.latest_collection, is_end=True)
        ):
            self.latest_collection = collection_end

        _add_counter(self.mol_types, report.get("mol_type"))
        purpose = _clean_enum(report.get("purpose_of_sampling"), "PURPOSE_OF_SAMPLING_")
        if purpose and purpose != "Unknown":
            _add_counter(self.purposes, purpose)
        _add_counter(self.lab_hosts, report.get("lab_host"))

        for place in _sample_location(report):
            key = "|".join(str(place.get(k, "")) for k in ("name", "alternateName"))
            _add_limited_dict(self.spatial_coverage, key, place)

        host = report.get("host") or {}
        host_names = host.get("infraspecific_names") or {}
        host_term = _taxonomy_hint(
            host.get("tax_id"),
            host.get("organism_name"),
        )
        if host_term:
            _add_limited_dict(self.hosts, host_term.get("identifier") or host_term.get("name"), host_term)
        _add_counter(self.keywords, host.get("common_name"))
        _add_counter(self.sample_sexes, host_names.get("sex"))
        _add_counter(self.sample_alternate_names, host_names.get("isolate"))
        for genotype in _sample_associated_genotype(report):
            _add_counter(self.sample_genotypes, genotype)

        for value in _as_list(report.get("bioprojects")):
            _add_counter(self.bioprojects, value)
        biosample = _biosample_accession(report)
        _add_counter(self.biosamples, biosample)
        for value in _as_list(report.get("sra_accessions")):
            _add_counter(self.sra_accessions, value)

        submitter = report.get("submitter") or {}
        affiliation = _clean_string(submitter.get("affiliation"))
        for name in _as_list(submitter.get("names")):
            clean_name = _clean_string(name)
            if not clean_name or clean_name in self.authors or len(self.authors) >= MAX_AGGREGATE_VALUES:
                continue
            person = {"@type": "Person", "name": clean_name}
            affiliation_obj = _affiliation_from_value(affiliation)
            if affiliation_obj:
                person["affiliation"] = affiliation_obj
            self.authors[clean_name] = person

        if len(self.example_works) < MAX_EXAMPLES:
            example = _example_work_from_report(report)
            if example:
                self.example_works.append(example)

        if len(self.sample_examples) < MAX_EXAMPLES:
            sample = _sample_from_report(report)
            if sample:
                self.sample_examples.append(sample)

    def _infectious_agent(self) -> dict[str, Any]:
        return _taxonomy_hint(self.tax_id, self.virus_name) or {"@type": "DefinedTerm", "identifier": self.tax_id}

    def _sample_collection(self) -> Optional[dict[str, Any]]:
        sample: dict[str, Any] = {
            "@type": "SampleCollection",
            "numberOfItems": {
                "@type": "QuantitativeValue",
                "value": self.record_count,
                "unitText": "samples",
            },
        }

        if self.sample_examples:
            sample["itemListElement"] = _dedupe(self.sample_examples)

        aggregate: dict[str, Any] = {}
        sample_types = [
            {"@type": "DefinedTerm", "name": value}
            for value in _counter_values(self.sample_sources, 25)
        ]
        sample_types.extend(
            {"@type": "DefinedTerm", "name": value}
            for value in _counter_values(self.mol_types, 25)
        )
        if sample_types:
            aggregate["sampleType"] = _dedupe(sample_types)

        purposes = _counter_values(self.purposes, 25)
        if purposes:
            aggregate["experimentalPurpose"] = purposes

        lab_hosts = _counter_values(self.lab_hosts, 25)
        if lab_hosts:
            aggregate["cellType"] = [{"@type": "DefinedTerm", "name": value} for value in lab_hosts]
            aggregate["sampleProcess"] = [f"Passaged in {value}" for value in lab_hosts]

        sexes = _counter_values(self.sample_sexes, 10)
        if sexes:
            aggregate["sex"] = sexes

        genotypes = _counter_values(self.sample_genotypes, 25)
        if genotypes:
            aggregate["associatedGenotype"] = genotypes

        alternate_names = _counter_values(self.sample_alternate_names, 25)
        if alternate_names:
            aggregate["alternateName"] = alternate_names

        if aggregate:
            sample["aggregateElement"] = aggregate

        if self.earliest_collection or self.latest_collection:
            sample["temporalCoverage"] = {
                "@type": "TemporalInterval",
                "temporalType": "sample collection",
            }
            if self.earliest_collection:
                sample["temporalCoverage"]["startDate"] = self.earliest_collection
            if self.latest_collection:
                sample["temporalCoverage"]["endDate"] = self.latest_collection

        return sample if len(sample) > 2 or self.sample_examples else None

    def _is_part_of(self) -> list[dict[str, Any]]:
        items = []
        for accession in _counter_values(self.bioprojects, 25):
            items.append(
                {
                    "@type": "CreativeWork",
                    "identifier": accession,
                    "url": _ncbi_url("bioproject", accession),
                }
            )
        return items

    def _has_part(self) -> list[dict[str, Any]]:
        items = []
        for accession in _counter_values(self.accessions, 25):
            items.append(
                {
                    "@type": "CreativeWork",
                    "identifier": accession,
                    "url": _ncbi_url("nuccore", accession),
                }
            )
        for accession in _counter_values(self.sra_accessions, 25):
            items.append(
                {
                    "@type": "Dataset",
                    "identifier": accession,
                    "url": _ncbi_url("sra", accession),
                }
            )
        return _dedupe(items)

    def _data_collection_additional_properties(self) -> list[dict[str, Any]]:
        properties = []
        completeness_summary = [
            f"{name}: {count}" for name, count in self.completeness.most_common(10)
        ]
        if completeness_summary:
            prop = _make_property("Completeness distribution", completeness_summary)
            if prop:
                properties.append(prop)

        source_db_summary = [
            f"{name}: {count}" for name, count in self.source_databases.most_common(10)
        ]
        if source_db_summary:
            prop = _make_property("Source database distribution", source_db_summary)
            if prop:
                properties.append(prop)
        return properties

    def _collection_record_count(self, collection: dict[str, Any]) -> int:
        key = collection["key"]
        if key == "nucleotide":
            return self.record_count
        if key == "protein":
            return self.protein_record_count
        if key == "assembly":
            return self.assembly_record_count
        return 0

    def to_records(self) -> Iterator[dict[str, Any]]:
        for collection in NCBI_VIRUS_COLLECTIONS:
            if self._collection_record_count(collection):
                yield self.to_record(collection)

    def to_record(self, collection: dict[str, Any] = NUCLEOTIDE_COLLECTION) -> dict[str, Any]:
        name = self.virus_name or f"NCBI Taxonomy {self.tax_id}"
        url = _virus_search_url(self.tax_id, name, collection["seq_type"])
        record_count = self._collection_record_count(collection)
        count_text = f"{record_count:,}"
        record_name = collection["name_template"].format(organism_name=name)
        record_description = collection["description_template"].format(organism_name=name)
        # The names most of its records go by, so the record is found by them as well
        organism_names = _counter_values(self.organism_names, 5)
        covered = (
            f" and the taxa below this species. Organism names in these records include {'; '.join(organism_names)}"
            if organism_names
            else ""
        )

        record: dict[str, Any] = {
            "_id": f"ncbi_virus_{self.tax_id}_{collection['id_suffix']}",
            "@type": "DataCollection",
            "identifier": f"ncbi-virus:{collection['seq_type'].lower()}:taxonomy:{self.tax_id}",
            "name": record_name,
            "description": (
                f"{record_description} This DataCollection describes "
                f"{count_text} records from the NCBI Virus {collection['tab_label']} for "
                f"NCBI Taxonomy ID {self.tax_id}{covered}. For more details, visit: {url}"
            ),
            "url": url,
            "about": copy.deepcopy(collection["about"]),
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": SOURCE_NAME,
                "url": SOURCE_URL,
                "description": SOURCE_DESCRIPTION,
                "archivedAt": url,
                "versionDate": dt.datetime.now(dt.timezone.utc).date().isoformat(),
            },
            "conditionsOfAccess": "Open",
            "isAccessibleForFree": True,
            "license": LICENSE,
            "usageInfo": copy.deepcopy(USAGE_INFO),
            "topicCategory": copy.deepcopy(TOPIC_CATEGORY),
            "measurementTechnique": copy.deepcopy(MEASUREMENT_TECHNIQUE),
            "variableMeasured": copy.deepcopy(collection["variable_measured"]),
            "collectionSize": {
                "@type": "QuantitativeValue",
                "minValue": record_count,
                "unitText": collection["unit_text"],
            },
            "infectiousAgent": self._infectious_agent(),
            "isBasedOn": self._is_based_on(record_name, collection),
        }

        if self.latest_update:
            record["date"] = self.latest_update
            record["dateModified"] = self.latest_update
        if self.earliest_release:
            record["dateCreated"] = self.earliest_release
            record["datePublished"] = self.earliest_release
        if self.earliest_release or self.latest_update:
            record["temporalCoverage"] = {"@type": "TemporalInterval"}
            if self.earliest_release:
                record["temporalCoverage"]["startDate"] = self.earliest_release
            if self.latest_update:
                record["temporalCoverage"]["endDate"] = self.latest_update

        if self.hosts:
            record["species"] = list(self.hosts.values())
        if self.spatial_coverage:
            record["spatialCoverage"] = list(self.spatial_coverage.values())
        if collection.get("include_nucleotide_examples") and self.example_works:
            record["exampleOfWork"] = _dedupe(self.example_works)

        sample = self._sample_collection()
        if sample:
            record["sample"] = sample

        is_part_of = self._is_part_of()
        if is_part_of:
            record["isPartOf"] = is_part_of

        if collection.get("include_nucleotide_parts"):
            has_part = self._has_part()
            if has_part:
                record["hasPart"] = has_part

        if self.authors:
            record["author"] = list(self.authors.values())

        if self.source_databases:
            record["sdPublisher"] = [
                {"@type": "Organization", "name": name}
                for name in _counter_values(self.source_databases, 10)
            ]

        keywords = []
        keywords.extend(_counter_values(self.keywords, 25))
        keywords.extend(_counter_values(self.virus_common_names, 25))
        keywords.extend(_counter_values(self.organism_names, 25))
        keywords.extend(_counter_values(self.virus_strains, 25))
        keywords.extend(_counter_values(self.pangolin, 25))
        if keywords:
            record["keywords"] = _dedupe(keywords)

        additional = self._data_collection_additional_properties()
        if additional:
            record["additionalProperty"] = additional

        return record

    def _is_based_on(self, record_name: str, collection: dict[str, Any]) -> list[dict[str, Any]]:
        targets: list[str] = [
            _report_api_url(self.tax_id),
            _virus_search_url(self.tax_id, self.virus_name or self.tax_id, collection["seq_type"]),
        ]
        if collection["key"] == "assembly":
            targets.append(VIRUS_VARIATION_SEARCH_URL)
        about_name = collection["about"][0]["name"]

        action_obj = {
            "@type": "Action",
            "name": "DataCollection Generation Process in the NIAID Data Ecosystem",
            "disambiguatingDescription": (
                f"How this NCBI Virus {record_name} DataCollection Record was "
                "generated for the NIAID Data Ecosystem."
            ),
            "description": (
                f"This record aggregated NCBI Virus {about_name} "
                "data into a single collection, grouped by NCBI Taxonomy "
                "species with the taxa below each species counted toward it. "
                "Collection size, temporal coverage, and dates are derived "
                "from the underlying records; descriptive fields such as "
                "measurement technique and conditions of access are manually "
                "curated."
            ),
            "actionProcess": {
                "@type": "HowTo",
                "step": copy.deepcopy(HOWTO_STEPS),
            },
            "target": _dedupe(targets),
        }

        source_obj = {
            "@type": "ResourceCatalog",
            "name": SOURCE_NAME,
            "url": SOURCE_CATALOG_RECORD,
        }

        return [action_obj, source_obj]


# ---------------------------------------------------------------------------
# SQLite cache / resume support
# ---------------------------------------------------------------------------


class VirusSQLiteCache:
    def __init__(self, seed_taxa: list[str]) -> None:
        self.seed_taxa = seed_taxa
        self.db_path = os.path.join(CACHE_DIR, CACHE_DB)
        self.signature = self._build_signature()
        self.complete_and_fresh = False

    def _build_signature(self) -> str:
        payload = {
            "schema": CACHE_SCHEMA_VERSION,
            "api_base": API_BASE,
            "seed_taxa": self.seed_taxa,
            "page_size": min(PAGE_SIZE, 1000),
            "max_pages_per_seed": MAX_PAGES_PER_SEED,
            "max_records_per_seed": MAX_RECORDS_PER_SEED,
            "max_examples": MAX_EXAMPLES,
            "max_aggregate_values": MAX_AGGREGATE_VALUES,
            "dedup_accessions": DEDUP_ACCESSIONS,
        }
        raw = json.dumps(payload, sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(raw.encode("utf-8")).hexdigest()

    def _connect(self) -> sqlite3.Connection:
        con = sqlite3.connect(self.db_path, timeout=60)
        con.execute("PRAGMA journal_mode=WAL")
        con.execute("PRAGMA synchronous=NORMAL")
        return con

    def _init_schema(self) -> None:
        os.makedirs(CACHE_DIR, exist_ok=True)
        with self._connect() as con:
            con.execute(
                """CREATE TABLE IF NOT EXISTS metadata (
                    name text NOT NULL PRIMARY KEY,
                    value text NOT NULL
                )"""
            )
            con.execute(
                """CREATE TABLE IF NOT EXISTS taxon_progress (
                    seed_taxon text NOT NULL PRIMARY KEY,
                    status text NOT NULL,
                    next_page_token text,
                    pages_fetched integer NOT NULL DEFAULT 0,
                    records_seen integer NOT NULL DEFAULT 0,
                    total_count integer,
                    updated_at text NOT NULL
                )"""
            )
            con.execute(
                """CREATE TABLE IF NOT EXISTS taxon_aggregates (
                    tax_id text NOT NULL PRIMARY KEY,
                    data text NOT NULL,
                    updated_at text NOT NULL
                )"""
            )
            con.execute(
                """CREATE TABLE IF NOT EXISTS seen_accessions (
                    accession text NOT NULL PRIMARY KEY
                )"""
            )
            con.execute(
                """CREATE TABLE IF NOT EXISTS species_taxa (
                    tax_id text NOT NULL PRIMARY KEY
                )"""
            )

    def _metadata_value(self, con: sqlite3.Connection, name: str) -> Optional[str]:
        row = con.execute("SELECT value FROM metadata WHERE name=?", (name,)).fetchone()
        return row[0] if row else None

    def _upsert_metadata(self, con: sqlite3.Connection, name: str, value: str) -> None:
        con.execute(
            """INSERT INTO metadata VALUES(?, ?)
               ON CONFLICT(name) DO UPDATE SET value=excluded.value""",
            (name, value),
        )

    def _today(self) -> str:
        return dt.datetime.now(dt.timezone.utc).date().isoformat()

    def _now(self) -> str:
        return dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    def _is_expired(self, con: sqlite3.Connection) -> bool:
        date_created = self._metadata_value(con, "date_created")
        if not date_created:
            return True
        try:
            created = dt.date.fromisoformat(date_created)
        except ValueError:
            return True
        today = dt.datetime.now(dt.timezone.utc).date()
        return today - created >= dt.timedelta(days=CACHE_EXPIRE_DAYS)

    def _migrate_taxonomy_hints(self, con: sqlite3.Connection) -> None:
        if self._metadata_value(con, "taxonomy_hint_version") == CACHE_TAXONOMY_HINT_VERSION:
            return

        rows = con.execute("SELECT tax_id, data FROM taxon_aggregates").fetchall()
        now = self._now()
        migrated = 0
        for tax_id, raw_data in rows:
            try:
                data = json.loads(raw_data)
            except json.JSONDecodeError:
                logger.warning("Skipping unreadable NCBI Virus cache row for tax_id=%s", tax_id)
                continue

            hosts = data.get("hosts")
            if not isinstance(hosts, dict):
                continue

            changed = False
            minimal_hosts: dict[str, Any] = {}
            for key, host in hosts.items():
                if isinstance(host, dict):
                    hint = _cached_taxonomy_hint(host)
                    if hint:
                        hint_key = hint.get("identifier") or hint.get("name") or key
                        minimal_hosts[hint_key] = hint
                        changed = changed or hint != host or hint_key != key
                        continue
                minimal_hosts[key] = host

            if not changed:
                continue

            data["hosts"] = minimal_hosts
            con.execute(
                "UPDATE taxon_aggregates SET data=?, updated_at=? WHERE tax_id=?",
                (
                    json.dumps(data, sort_keys=True, separators=(",", ":")),
                    now,
                    tax_id,
                ),
            )
            migrated += 1

        self._upsert_metadata(con, "taxonomy_hint_version", CACHE_TAXONOMY_HINT_VERSION)
        if migrated:
            self._upsert_metadata(con, "date_updated", self._today())
            logger.info("Migrated %s NCBI Virus cached taxonomy aggregate rows", migrated)

    def prepare(self) -> None:
        self._init_schema()
        with self._connect() as con:
            cached_signature = self._metadata_value(con, "cache_signature")
            load_complete = self._metadata_value(con, "load_complete") == "true"
            schema_version = self._metadata_value(con, "schema_version")

            if cached_signature != self.signature or schema_version != CACHE_SCHEMA_VERSION:
                reason = "signature changed" if cached_signature else "cache missing"
                self.new_cache(con, reason)
                return

            if self._is_expired(con):
                self.new_cache(con, "cache expired")
                return

            self._migrate_taxonomy_hints(con)

            if load_complete:
                logger.info("Using complete NCBI Virus SQLite cache at %s", self.db_path)
                self.complete_and_fresh = True
                return

            if RESUME_INCOMPLETE_CACHE:
                logger.info("Resuming incomplete NCBI Virus SQLite cache at %s", self.db_path)
                return

            self.new_cache(con, "incomplete cache resume disabled")

    def new_cache(self, con: Optional[sqlite3.Connection] = None, reason: str = "requested") -> None:
        close_con = con is None
        con = con or self._connect()
        try:
            logger.info("Creating new NCBI Virus SQLite cache at %s (%s)", self.db_path, reason)
            con.execute("DELETE FROM taxon_progress")
            con.execute("DELETE FROM taxon_aggregates")
            con.execute("DELETE FROM seen_accessions")
            con.execute("DELETE FROM species_taxa")
            con.execute("DELETE FROM metadata")
            self._upsert_metadata(con, "date_created", self._today())
            self._upsert_metadata(con, "date_updated", self._today())
            self._upsert_metadata(con, "load_complete", "false")
            self._upsert_metadata(con, "schema_version", CACHE_SCHEMA_VERSION)
            self._upsert_metadata(con, "cache_signature", self.signature)
            self._upsert_metadata(con, "taxonomy_hint_version", CACHE_TAXONOMY_HINT_VERSION)
            self.complete_and_fresh = False
        finally:
            if close_con:
                con.commit()
                con.close()

    def mark_complete(self) -> None:
        with self._connect() as con:
            self._upsert_metadata(con, "load_complete", "true")
            self._upsert_metadata(con, "date_updated", self._today())
        self.complete_and_fresh = True
        logger.info("Marked NCBI Virus SQLite cache complete")

    def seed_progress(self, seed_taxon: str) -> dict[str, Any]:
        with self._connect() as con:
            row = con.execute(
                """SELECT status, next_page_token, pages_fetched, records_seen, total_count
                   FROM taxon_progress WHERE seed_taxon=?""",
                (seed_taxon,),
            ).fetchone()
        if not row:
            return {
                "status": "not_started",
                "next_page_token": None,
                "pages_fetched": 0,
                "records_seen": 0,
                "total_count": None,
            }
        return {
            "status": row[0],
            "next_page_token": row[1],
            "pages_fetched": int(row[2] or 0),
            "records_seen": int(row[3] or 0),
            "total_count": row[4],
        }

    def records_seen(self) -> int:
        """How many reports the crawl has read, over all seeds."""
        with self._connect() as con:
            row = con.execute("SELECT SUM(records_seen) FROM taxon_progress").fetchone()
        return int(row[0] or 0)

    def species_ids(self) -> set[str]:
        """The species-rank taxa, listed once per cache so a resumed crawl groups its reports the same way."""
        with self._connect() as con:
            species_ids = {row[0] for row in con.execute("SELECT tax_id FROM species_taxa")}
        if species_ids:
            return species_ids

        species_ids = _fetch_species_ids()
        with self._connect() as con:
            con.executemany("INSERT OR IGNORE INTO species_taxa VALUES(?)", [(tax_id,) for tax_id in species_ids])
        return species_ids

    def load_accumulator(self, tax_id: str) -> Optional[TaxonAccumulator]:
        with self._connect() as con:
            row = con.execute("SELECT data FROM taxon_aggregates WHERE tax_id=?", (tax_id,)).fetchone()
        if not row:
            return None
        return TaxonAccumulator.from_cache_dict(json.loads(row[0]))

    def has_seen_accession(self, accession: str) -> bool:
        with self._connect() as con:
            row = con.execute("SELECT accession FROM seen_accessions WHERE accession=?", (accession,)).fetchone()
        return row is not None

    def save_page(
        self,
        seed_taxon: str,
        accumulators: dict[str, TaxonAccumulator],
        touched_taxa: set[str],
        seen_accessions: list[str],
        next_page_token: Optional[str],
        pages_fetched: int,
        records_seen: int,
        total_count: Optional[int],
        status: str,
    ) -> None:
        now = self._now()
        with self._connect() as con:
            for tax_id in sorted(touched_taxa, key=lambda value: int(value) if value.isdigit() else value):
                con.execute(
                    """INSERT INTO taxon_aggregates VALUES(?, ?, ?)
                       ON CONFLICT(tax_id) DO UPDATE SET
                       data=excluded.data,
                       updated_at=excluded.updated_at""",
                    (
                        tax_id,
                        json.dumps(
                            accumulators[tax_id].to_cache_dict(),
                            sort_keys=True,
                            separators=(",", ":"),
                        ),
                        now,
                    ),
                )

            for accession in seen_accessions:
                con.execute(
                    "INSERT OR IGNORE INTO seen_accessions VALUES(?)",
                    (accession,),
                )

            con.execute(
                """INSERT INTO taxon_progress VALUES(?, ?, ?, ?, ?, ?, ?)
                   ON CONFLICT(seed_taxon) DO UPDATE SET
                   status=excluded.status,
                   next_page_token=excluded.next_page_token,
                   pages_fetched=excluded.pages_fetched,
                   records_seen=excluded.records_seen,
                   total_count=excluded.total_count,
                   updated_at=excluded.updated_at""",
                (
                    seed_taxon,
                    status,
                    next_page_token,
                    pages_fetched,
                    records_seen,
                    total_count,
                    now,
                ),
            )

        logger.info(
            "Cached NCBI Virus seed %s page progress: status=%s pages=%s records=%s touched_taxa=%s",
            seed_taxon,
            status,
            pages_fetched,
            records_seen,
            len(touched_taxa),
        )

    def iter_accumulators(self) -> Iterator[TaxonAccumulator]:
        con = self._connect()
        try:
            cursor = con.execute("SELECT data FROM taxon_aggregates ORDER BY CAST(tax_id AS INTEGER)")
            count = 0
            for row in cursor:
                count += 1
                if count % 10000 == 0:
                    logger.info("Loaded %s NCBI Virus cached aggregate records", count)
                yield TaxonAccumulator.from_cache_dict(json.loads(row[0]))
            logger.info("Finished loading %s NCBI Virus cached aggregate records", count)
        finally:
            con.close()


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------


def _tax_id_sort_key(value: str) -> Any:
    return int(value) if value.isdigit() else value


def _add_report_to_accumulators(
    report: dict[str, Any],
    accumulators: dict[str, TaxonAccumulator],
    species_ids: set[str],
    cache: Optional[VirusSQLiteCache] = None,
) -> Optional[str]:
    """Count a report toward its species. Returns the species tax ID, or None for a report left out."""
    accession = _report_accession(report)
    virus = report.get("virus") or {}
    if not _clean_string(virus.get("tax_id")):
        logger.warning("Skipping NCBI Virus report without virus.tax_id: %s", accession)
        return None

    # A report identified only to a genus or higher taxon belongs to no species collection
    species = _species_node(virus.get("lineage"), species_ids)
    if species is None:
        return None
    tax_id = _clean_string(species.get("tax_id"))

    accumulator = accumulators.get(tax_id)
    if accumulator is None and cache is not None:
        accumulator = cache.load_accumulator(tax_id)
    if accumulator is None:
        accumulator = TaxonAccumulator(tax_id)
    if not accumulator.virus_name:
        accumulator.virus_name = _clean_string(species.get("name"))
    accumulators[tax_id] = accumulator
    accumulator.add(report)
    return tax_id


def _check_species_coverage(records_seen: int, records_counted: int) -> None:
    """Fail the crawl when too many of the reports read found no species to count toward."""
    left_out = records_seen - records_counted
    logger.info("Left out %d of %d NCBI Virus reports with no species in their lineage", left_out, records_seen)
    # Raising here discards this crawl's file, and the hub keeps the last one.
    if left_out > MAX_WITHOUT_SPECIES * records_seen:
        raise RuntimeError(
            f"{left_out} of the {records_seen} NCBI Virus reports read have no species in their lineage "
            f"(NCBI_VIRUS_MAX_WITHOUT_SPECIES={MAX_WITHOUT_SPECIES})"
        )


def _apply_assembly_tab_counts_for_seed(
    seed_taxon: str,
    accumulators: dict[str, TaxonAccumulator],
    cache: Optional[VirusSQLiteCache] = None,
) -> set[str]:
    counts = _fetch_tab_counts_for_seed(seed_taxon, "Genome")
    touched_taxa: set[str] = set()
    if not counts:
        return touched_taxa

    for tax_id, count in counts.items():
        accumulator = accumulators.get(tax_id)
        if accumulator is None and cache is not None:
            accumulator = cache.load_accumulator(tax_id)
        if accumulator is None:
            continue

        # Added, not set: seeds that lie below one species each count a part of it
        accumulator.assembly_record_count += count
        accumulators[tax_id] = accumulator
        touched_taxa.add(tax_id)

    logger.info(
        "Applied NCBI Virus Assembly tab counts for seed %s to %d of %d taxa",
        seed_taxon,
        len(touched_taxa),
        len(counts),
    )
    return touched_taxa


def _parse_without_cache(seed_taxa: list[str]) -> Iterator[dict[str, Any]]:
    accumulators: dict[str, TaxonAccumulator] = {}
    seen_accessions: set[str] = set()
    records_seen = 0
    logger.info("Starting NCBI Virus parse with %d seed taxa", len(seed_taxa))
    species_ids = _fetch_species_ids()

    for seed_taxon in seed_taxa:
        seed_records = 0
        for report in _fetch_reports_for_seed(seed_taxon):
            accession = _report_accession(report)
            if DEDUP_ACCESSIONS and accession:
                if accession in seen_accessions:
                    continue
                seen_accessions.add(accession)

            records_seen += 1
            if _add_report_to_accumulators(report, accumulators, species_ids):
                seed_records += 1

        _apply_assembly_tab_counts_for_seed(seed_taxon, accumulators)
        logger.info("Seed taxon %s contributed %d source records", seed_taxon, seed_records)

    logger.info("Built %d NCBI Virus DataCollection groups", len(accumulators))
    for tax_id in sorted(accumulators, key=_tax_id_sort_key):
        yield from accumulators[tax_id].to_records()
    _check_species_coverage(records_seen, sum(accumulator.record_count for accumulator in accumulators.values()))


def _cached_records(cache: VirusSQLiteCache) -> Iterator[dict[str, Any]]:
    records_counted = 0
    for accumulator in cache.iter_accumulators():
        records_counted += accumulator.record_count
        yield from accumulator.to_records()
    # A cache that fails this check fails on every run until it expires or is removed
    _check_species_coverage(cache.records_seen(), records_counted)


def _parse_with_cache(seed_taxa: list[str], cache: VirusSQLiteCache) -> Iterator[dict[str, Any]]:
    cache.prepare()
    if cache.complete_and_fresh:
        yield from _cached_records(cache)
        return

    logger.info("Starting cached NCBI Virus parse with %d seed taxa", len(seed_taxa))
    species_ids = cache.species_ids()
    for seed_taxon in seed_taxa:
        progress = cache.seed_progress(seed_taxon)
        if progress["status"] in {"complete", "limited"}:
            logger.info(
                "Skipping cached NCBI Virus seed %s; status=%s pages=%s records=%s",
                seed_taxon,
                progress["status"],
                progress["pages_fetched"],
                progress["records_seen"],
            )
            continue

        page_token = progress["next_page_token"]
        pages_fetched = progress["pages_fetched"]
        records_seen = progress["records_seen"]
        total_count = progress["total_count"]
        accumulators: dict[str, TaxonAccumulator] = {}
        page_size = _default_report_page_size()

        while True:
            logger.info(
                "Fetching NCBI Virus reports for taxon %s page %s page_size=%s",
                seed_taxon,
                pages_fetched + 1,
                page_size,
            )
            try:
                data = _fetch_report_page(seed_taxon, page_token, page_size=page_size)
            except NCBIHTTPError as exc:
                reduced_page_size = _reduced_report_page_size(page_size)
                if not _can_retry_with_smaller_page(exc, page_size) or reduced_page_size is None:
                    raise
                logger.warning(
                    "NCBI Virus request failed after retries for taxon %s page %s; "
                    "reducing page_size from %s to %s and retrying from the same cache cursor",
                    seed_taxon,
                    pages_fetched + 1,
                    page_size,
                    reduced_page_size,
                )
                page_size = reduced_page_size
                continue
            reports = data.get("reports") or []
            total_count = data.get("total_count", total_count)
            next_page_token = data.get("next_page_token") or data.get("nextPageToken")

            if pages_fetched == 0:
                logger.info("Taxon %s report total_count: %s", seed_taxon, total_count)

            if not reports:
                cache.save_page(
                    seed_taxon=seed_taxon,
                    accumulators=accumulators,
                    touched_taxa=set(),
                    seen_accessions=[],
                    next_page_token=None,
                    pages_fetched=pages_fetched,
                    records_seen=records_seen,
                    total_count=total_count,
                    status="complete",
                )
                count_touched_taxa = _apply_assembly_tab_counts_for_seed(seed_taxon, accumulators, cache=cache)
                if count_touched_taxa:
                    cache.save_page(
                        seed_taxon=seed_taxon,
                        accumulators=accumulators,
                        touched_taxa=count_touched_taxa,
                        seen_accessions=[],
                        next_page_token=None,
                        pages_fetched=pages_fetched,
                        records_seen=records_seen,
                        total_count=total_count,
                        status="complete",
                    )
                break

            touched_taxa: set[str] = set()
            page_seen_accessions: list[str] = []
            page_seen_lookup: set[str] = set()
            accepted_count = 0

            for report in reports:
                if MAX_RECORDS_PER_SEED and records_seen + accepted_count >= MAX_RECORDS_PER_SEED:
                    break

                accession = _report_accession(report)
                if DEDUP_ACCESSIONS and accession:
                    if accession in page_seen_lookup or cache.has_seen_accession(accession):
                        continue
                    page_seen_lookup.add(accession)
                    page_seen_accessions.append(accession)

                tax_id = _add_report_to_accumulators(report, accumulators, species_ids, cache=cache)
                if tax_id:
                    touched_taxa.add(tax_id)
                # A report left out is still seen, so the share left out is known at the end
                accepted_count += 1

            records_seen += accepted_count
            pages_fetched += 1

            status = "in_progress"
            token_to_store = next_page_token
            if MAX_RECORDS_PER_SEED and records_seen >= MAX_RECORDS_PER_SEED:
                status = "limited"
                token_to_store = None
                logger.info("Reached NCBI_VIRUS_MAX_RECORDS_PER_SEED=%s for %s", MAX_RECORDS_PER_SEED, seed_taxon)
            elif MAX_PAGES_PER_SEED and pages_fetched >= MAX_PAGES_PER_SEED:
                status = "limited"
                token_to_store = None
                logger.info("Reached NCBI_VIRUS_MAX_PAGES_PER_SEED=%s for %s", MAX_PAGES_PER_SEED, seed_taxon)
            elif not next_page_token:
                status = "complete"
                token_to_store = None

            cache.save_page(
                seed_taxon=seed_taxon,
                accumulators=accumulators,
                touched_taxa=touched_taxa,
                seen_accessions=page_seen_accessions,
                next_page_token=token_to_store,
                pages_fetched=pages_fetched,
                records_seen=records_seen,
                total_count=total_count,
                status=status,
            )

            if status in {"complete", "limited"}:
                count_touched_taxa = _apply_assembly_tab_counts_for_seed(seed_taxon, accumulators, cache=cache)
                if count_touched_taxa:
                    cache.save_page(
                        seed_taxon=seed_taxon,
                        accumulators=accumulators,
                        touched_taxa=count_touched_taxa,
                        seen_accessions=[],
                        next_page_token=None,
                        pages_fetched=pages_fetched,
                        records_seen=records_seen,
                        total_count=total_count,
                        status=status,
                    )
                break

            page_token = next_page_token
            _sleep_between_requests()

    cache.mark_complete()
    yield from _cached_records(cache)


def parse() -> Iterator[dict[str, Any]]:
    """Yield NCBI Virus DataCollection records grouped by viral species and result tab."""
    seed_taxa = _discover_seed_taxa()
    if USE_SQL_CACHE:
        yield from _parse_with_cache(seed_taxa, VirusSQLiteCache(seed_taxa))
    else:
        yield from _parse_without_cache(seed_taxa)


if __name__ == "__main__":
    for record in parse():
        print(json.dumps(record, sort_keys=True))
