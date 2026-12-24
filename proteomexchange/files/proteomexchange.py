import datetime
import json
import logging
import os
import re
import sqlite3
import time

import requests
from requests.adapters import HTTPAdapter
from sql_database import NDEDatabase
from urllib3.util.retry import Retry

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s", level=logging.INFO, datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger("nde-logger")

PROXI_BASE = "https://proteomecentral.proteomexchange.org/api/proxi/v0.1"
GET_DATASET_URL = "https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID={}"
# ProteomeCentral answers some dataset requests with an empty record, with the SDRF tables
# alone, or with another dataset's record, history or tables (about 1% of a crawl's requests,
# and not the same datasets each time). Those datasets are asked for again after the others.
REASK_PASSES = 3
REASK_WAIT = 300  # seconds before each pass
# The share of the listed datasets that may end up without a record.
MAX_MISSING = 0.05
# A dataset accession in a link, without the R that starts a reprocessed dataset's.
LINKED_ACCESSION = re.compile(r"PXD\d+")
# The most files a Dataset record lists. PXD082223 lists 237,218, which makes its record
# 63 MB, and the hub drops a record of 16 MiB or more. Samples keep their own files' links.
MAX_FILES = 40000

# The hosting repository's page for the dataset, PRIDE's first.
DATASET_URI_TERMS = (
    "PRIDE project URI",
    "iProX dataset URI",
    "jPOST dataset URI",
    "MassIVE dataset URI",
    "Panorama Public dataset URI",
    "PeptideAtlas dataset URI",
)
# The dataset's accession in its hosting repository.
REPOSITORY_ID_TERMS = (
    "MassIVE dataset identifier",
    "jPOST dataset identifier",
    "iProX dataset identifier",
)
KEYWORD_TERMS = ("submitter keyword", "curator keyword", "ProteomeXchange project tag")
# The repository a reanalysis's parent dataset is in, by the term that names the parent.
PARENT_DATASETS = {
    "ProteomeXchange accession number": (
        {"@type": "DataCatalog", "name": "ProteomeXchange", "url": "https://www.proteomexchange.org/"},
        GET_DATASET_URL,
    ),
    "jPOST dataset identifier": (
        {"@type": "DataCatalog", "name": "jPOST Repository", "url": "https://repository.jpostdb.org/"},
        "https://repository.jpostdb.org/entry/{}",
    ),
}
# Newer records prefix the NCBI TaxID with its namespace ("NEWT:9606", "NCBITaxon:9606").
TAXID_PREFIX = re.compile(r"^(NEWT|NCBITaxon|taxonomy):", re.IGNORECASE)

# The dataset's SDRF (sample and data relationship format) tables, served with
# resultType=extended, in order of preference. The AI-generated "agentic" table is never used.
SDRF_SOURCES = ("curated", "repository")
SDRF_SOURCE_NAME = "source name"
SDRF_ORGANISM = "characteristics[organism]"
SDRF_ORGANISM_PART = "characteristics[organism part]"
SDRF_CELL_TYPE = "characteristics[cell type]"
SDRF_DISEASE = "characteristics[disease]"
SDRF_SEX = "characteristics[sex]"
SDRF_DEVELOPMENTAL_STAGE = "characteristics[developmental stage]"
SDRF_AGE = "characteristics[age]"
SDRF_INSTRUMENT = "comment[instrument]"
SDRF_ACQUISITION_METHOD = "comment[proteomics data acquisition method]"
SDRF_DATA_FILE = "comment[data file]"
# The columns the samples are built from; the cache keeps only these.
SDRF_COLUMNS = (
    SDRF_SOURCE_NAME,
    SDRF_ORGANISM,
    SDRF_ORGANISM_PART,
    SDRF_CELL_TYPE,
    SDRF_DISEASE,
    SDRF_SEX,
    SDRF_DEVELOPMENTAL_STAGE,
    SDRF_AGE,
    SDRF_INSTRUMENT,
    SDRF_ACQUISITION_METHOD,
    SDRF_DATA_FILE,
)
# SDRF values for "does not apply" or "was not recorded".
SDRF_PLACEHOLDERS = {"", "not applicable", "not available", "n/a", "na", "none", "unknown", "not specified", "missing"}
# The disease value of a sample from a healthy donor.
HEALTHY = {"normal", "healthy"}
# An ontology value in key=value form, as in "NT=Orbitrap Fusion;AC=MS:1002416".
SDRF_ONTOLOGY_VALUE = re.compile(r"\s*(?:NT|AC)\s*=", re.IGNORECASE)
SDRF_KEY_VALUE = re.compile(r"(?:^|;)\s*([A-Za-z]{2})\s*=\s*([^;]*)")
# Ontologies whose terms resolve at purl.obolibrary.org, by their prefix's spelling there.
OBO_PREFIXES = {
    prefix.upper(): prefix
    for prefix in ("BTO", "CL", "CLO", "DOID", "HsapDv", "MmusDv", "MONDO", "MS", "NCBITaxon", "PATO", "UBERON")
}
# An SDRF age ("58Y", "8W") or age range ("40Y-50Y"), with its unit as a UO term.
SDRF_AGE_VALUE = re.compile(r"(\d+(?:\.\d+)?)\s*([YMWD])(?:\s*-\s*(\d+(?:\.\d+)?)\s*([YMWD]))?", re.IGNORECASE)
AGE_UNITS = {
    "Y": ("year", "UO:0000036"),
    "M": ("month", "UO:0000035"),
    "W": ("week", "UO:0000034"),
    "D": ("day", "UO:0000033"),
}
# Characters a source name cannot keep in a Sample _id.
ID_UNSAFE = re.compile(r"[^A-Za-z0-9._-]+")


def _get_session():
    """Create a requests session with retry logic and connection pooling."""
    session = requests.Session()
    retries = Retry(total=5, backoff_factor=2, status_forcelist=[500, 502, 503, 504])
    adapter = HTTPAdapter(max_retries=retries, pool_connections=10, pool_maxsize=10)
    session.mount("https://", adapter)
    return session


def _get_term(terms_list, term_name, field="value"):
    """Find a term by name in a list of {name, value, accession} dicts and return the specified field."""
    if not terms_list:
        return None
    for term in terms_list:
        if term.get("name") == term_name:
            val = term.get(field)
            if val and str(val).strip():
                return str(val).strip()
    return None


def _has_term(terms_list, term_name):
    """Check if a term with the given name exists in the list."""
    if not terms_list:
        return False
    return any(term.get("name") == term_name for term in terms_list)


def _unique(values):
    """`values` without repeats, compared case-insensitively, in their first-seen order."""
    seen = {}
    for value in values:
        seen.setdefault(value.casefold(), value)
    return list(seen.values())


def _identifier_date(dataset):
    """The date the PX identifier was assigned, which only the first history entries carry."""
    dates = [
        date for entry in dataset.get("datasetHistory") or [] if (date := _parse_date(entry.get("identifierDate")))
    ]
    return min(dates) if dates else None


def _published_date(dataset, announce_date):
    """The date of first release: announceDate, or the first announcement in the history when that is earlier.

    A repository that announces a dataset again moves announceDate to that day (PRIDE did so for
    some 14,000 datasets on 2024-10-22). The history keeps the first announcement. It gives it in
    UTC, so it can fall a day before the announceDate of the same event, which is then the one kept.
    """
    announced = _parse_date(announce_date) if announce_date else None
    firsts = [
        date for entry in dataset.get("datasetHistory") or [] if (date := _parse_date(entry.get("submissionDate")))
    ]
    first = min(firsts) if firsts else None
    if first and (
        not announced
        or datetime.date.fromisoformat(announced) - datetime.date.fromisoformat(first) > datetime.timedelta(days=1)
    ):
        return first
    return announced


def _parent_dataset(terms):
    """The dataset a reanalysis was derived from, as an isBasedOn entry, or None."""
    for term_name, (catalog, url_template) in PARENT_DATASETS.items():
        if parent := _get_term(terms, term_name):
            return {
                "@type": "CreativeWork",
                "identifier": parent,
                "url": url_template.format(parent),
                "includedInDataCatalog": dict(catalog),
            }
    return None


def _parse_date(date_str):
    """Parse various date formats to YYYY-MM-DD."""
    if not date_str or date_str == "missing":
        return None
    date_str = date_str.strip()
    # Remove timezone offset like +01:00
    date_str = re.sub(r"[+-]\d{2}:\d{2}$", "", date_str)
    for fmt in ("%Y-%m-%dT%H:%M:%SZ", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d"):
        try:
            return datetime.datetime.strptime(date_str, fmt).strftime("%Y-%m-%d")
        except ValueError:
            continue
    return None


def _get_latest_history(dataset):
    """Get the latest history entry from datasetHistory."""
    history = dataset.get("datasetHistory")
    if not history:
        return {}
    for entry in history:
        if entry.get("isLatestRevision") == "Y":
            return entry
    return history[-1] if history else {}


def _parse_authors_from_contacts(contacts):
    """Extract deduplicated author list from contacts array."""
    authors = []
    seen_names = set()
    for contact in contacts:
        terms = contact.get("terms", [])
        name = _get_term(terms, "contact name")
        if not name or name in seen_names:
            continue
        seen_names.add(name)
        author = {"@type": "Person", "name": name}
        affiliation = _get_term(terms, "contact affiliation")
        if affiliation:
            author["affiliation"] = {"@type": "Organization", "name": affiliation}
        authors.append(author)
    return authors


def _split_keywords(value):
    """A comma-separated keyword value as keywords, without the stray ": " some submitters start with."""
    return [k.strip(" :;") for k in str(value or "").split(",") if k.strip(" :;")]


def _parse_keywords_from_keyword_list(keyword_list_str):
    """Parse submitter and curator keywords and project tags from a datasetHistory keywordList string.

    Format: 'ProteomeXchange project tag: PRIME-XS Project; submitter keyword: spikes,TMT,Eriwinia;'
    """
    keywords = []
    if not keyword_list_str:
        return keywords
    for _, kw_str in re.findall(rf"({'|'.join(KEYWORD_TERMS)}):\s*([^;]+)", keyword_list_str):
        keywords.extend(_split_keywords(kw_str))
    return keywords


def _parse_citations_from_html(publication_html, dataset_doi=None):
    """Parse PubMed IDs and DOIs from the HTML publication string in datasetHistory.

    Format: '<a href="https://www.ncbi.nlm.nih.gov/pubmed/23692960" ...>text</a>; ...'
    Returns (pmids, citations): DOIs become citations only when there is no
    PubMed link, since both links can point to the same paper.
    """
    pmids, dois = [], []
    if not publication_html or publication_html == "no publication":
        return pmids, []

    for url in re.findall(r'href="([^"]+)"', publication_html):
        if "pubmed" in url:
            if pmid_match := re.search(r"/pubmed/(\d+)", url):
                pmids.append(pmid_match.group(1))
        elif "doi.org" in url:
            if (doi_match := re.search(r"doi\.org/(.+?)(?:\"|$)", url)) and doi_match.group(1).strip() != dataset_doi:
                dois.append(doi_match.group(1).strip())
    citations = [] if pmids else [{"@type": "ScholarlyArticle", "doi": doi} for doi in dois]
    return pmids, citations


def _is_own_record(dataset, pxd_id):
    """Whether ProteomeCentral's answer is the record of the dataset that was asked for."""
    accession = _get_term(dataset.get("identifiers"), "ProteomeXchange accession number")
    return (accession or "").upper() == pxd_id.upper()


def _has_own_history(dataset, pxd_id):
    """Whether the record's history is the dataset's own, going by the dataset each entry names.

    The history gives the dates and, when the record names no paper, the citation.
    """
    named = {
        str(entry.get("datasetIdentifier") or "").strip().upper() for entry in dataset.get("datasetHistory") or []
    }
    return not named - {"", pxd_id.upper()}


def _has_own_sdrf(dataset, pxd_id):
    """Whether the record's SDRF tables are the dataset's own, going by the accessions their links name."""
    metadata = dataset.get("sdrf_metadata") or {}
    links = [metadata.get("external_sdrf_ui_url"), metadata.get("external_sdrf_data_url")]
    for source in (metadata.get("sdrf_source") or {}).values():
        links += [(source or {}).get("ui_url"), (source or {}).get("data_url")]
    linked = {
        accession for link in links if isinstance(link, str) for accession in LINKED_ACCESSION.findall(link.upper())
    }
    return not linked or pxd_id.upper().removeprefix("R") in linked


def _compact_sdrf(dataset):
    """Replace an extended record's SDRF tables with the one the parser uses, cut to its columns.

    The curated SDRF wins over the repository's; the agentic one is never kept. Rows that
    repeat once the other columns are gone are kept once, so the cache stays small.
    """
    metadata = dataset.pop("sdrf_metadata", None) or {}
    for source in SDRF_SOURCES:
        entry = (metadata.get("sdrf_source") or {}).get(source) or {}
        table = entry.get("sdrf_data") or {}
        titles = [str(title).strip().lower() for title in table.get("titles") or []]
        if SDRF_SOURCE_NAME not in titles or not table.get("rows"):
            continue
        columns = [index for index, title in enumerate(titles) if title in SDRF_COLUMNS]
        rows = dict.fromkeys(
            tuple(row[index] if index < len(row) else None for index in columns) for row in table["rows"]
        )
        dataset["sdrf"] = {
            "titles": [titles[index] for index in columns],
            "rows": [list(row) for row in rows],
        }
        break
    return dataset


def _sdrf_value(value):
    """An SDRF cell's text, or None for an empty cell or a placeholder ("not available")."""
    text = " ".join(str(value).split()) if value is not None else ""
    return None if text.casefold() in SDRF_PLACEHOLDERS else text


def _sdrf_samples(dataset):
    """The SDRF's samples by source name, each with its distinct values per column, in table order."""
    sdrf = dataset.get("sdrf") or {}
    titles = sdrf.get("titles") or []
    samples = {}
    for row in sdrf.get("rows") or []:
        cells = list(zip(titles, row))
        if not (name := next((_sdrf_value(value) for title, value in cells if title == SDRF_SOURCE_NAME), None)):
            continue
        sample = samples.setdefault(name, {})
        for title, value in cells:
            if title != SDRF_SOURCE_NAME and (value := _sdrf_value(value)) and value not in sample.get(title, []):
                sample.setdefault(title, []).append(value)
    return samples


def _sdrf_term(value):
    """An SDRF value as a DefinedTerm. An "NT=name;AC=accession" value keeps its accession."""
    pairs = {}
    if SDRF_ONTOLOGY_VALUE.match(value):
        for key, text in SDRF_KEY_VALUE.findall(value):
            if text.strip():
                pairs.setdefault(key.upper(), text.strip())
    if not (name := pairs.get("NT") if pairs else value):
        return None
    term = {"@type": "DefinedTerm", "name": name}
    if accession := pairs.get("AC"):
        prefix, _, local = accession.partition(":")
        term["identifier"] = accession
        term["inDefinedTermSet"] = prefix.upper()
        if (obo_prefix := OBO_PREFIXES.get(prefix.upper())) and local:
            term["url"] = f"http://purl.obolibrary.org/obo/{obo_prefix}_{local}"
    return term


def _term_key(term):
    if term.get("@type") == "QuantitativeValue":
        return ("value", term.get("unitText"), term.get("minValue"), term.get("maxValue"))
    return ("term", str(term.get("identifier") or term.get("name")).casefold())


def _unique_terms(terms):
    """`terms` without None and without repeats (same accession, or same name when there is none)."""
    unique = {}
    for term in terms:
        if term:
            unique.setdefault(_term_key(term), term)
    return list(unique.values())


def _instrument_term(value):
    """An SDRF instrument as the dataset's instruments are written: MS terms keep their accession."""
    if not (term := _sdrf_term(value)):
        return None
    instrument = {"@type": "DefinedTerm", "name": term["name"]}
    # "url" is missing when the accession has no number ("AC=MS:").
    if str(term.get("identifier") or "").startswith("MS:") and "url" in term:
        instrument["identifier"] = term["identifier"]
        instrument["url"] = term["url"]
    return instrument


def _technique_term(value):
    """An SDRF acquisition method, capitalized the same way whatever case the SDRF used."""
    if term := _sdrf_term(value):
        term["name"] = term["name"][:1].upper() + term["name"][1:]
    return term


def _age(value):
    """An SDRF age ("58Y", "40Y-50Y") as a QuantitativeValue, or None when it has another form."""
    if not (match := SDRF_AGE_VALUE.fullmatch(value.strip())):
        return None
    low, unit, high, high_unit = match.groups()
    if high_unit and high_unit.upper() != unit.upper():
        return None
    unit_text, unit_code = AGE_UNITS[unit.upper()]
    low, high = float(low), float(high or low)
    return {
        "@type": "QuantitativeValue",
        "minValue": int(low) if low.is_integer() else low,
        "maxValue": int(high) if high.is_integer() else high,
        "unitText": unit_text,
        "unitCode": unit_code,
    }


def _organism_key(name):
    """An organism name without the common name PX adds in parentheses ("Homo sapiens (Human)")."""
    return re.sub(r"\s*\([^()]*\)$", "", name).strip().casefold()


def _species_term(value, dataset_species):
    """An SDRF organism, with the NCBI TaxID the dataset gives that organism."""
    term = _sdrf_term(value)
    if term and not term.get("identifier"):
        taxid = (dataset_species.get(_organism_key(term["name"])) or {}).get("identifier", "")
        if taxid := TAXID_PREFIX.sub("", taxid):
            term.update(identifier=f"NCBITAXON:{taxid}", inDefinedTermSet="NCBITAXON")
    return term


def _sample_fields(values, dataset_species):
    """One SDRF sample's values as Sample fields."""
    fields = {
        "species": _unique_terms(_species_term(value, dataset_species) for value in values.get(SDRF_ORGANISM, [])),
        "anatomicalStructure": _unique_terms(map(_sdrf_term, values.get(SDRF_ORGANISM_PART, []))),
        "cellType": _unique_terms(map(_sdrf_term, values.get(SDRF_CELL_TYPE, []))),
        "healthCondition": _unique_terms(
            _sdrf_term(value) for value in values.get(SDRF_DISEASE, []) if value.casefold() not in HEALTHY
        ),
        "sex": _unique([value.lower() for value in values.get(SDRF_SEX, [])]),
        "developmentalStage": _unique_terms(
            [_sdrf_term(value) for value in values.get(SDRF_DEVELOPMENTAL_STAGE, [])]
            + [_age(value) for value in values.get(SDRF_AGE, [])]
        ),
        "instrument": _unique_terms(map(_instrument_term, values.get(SDRF_INSTRUMENT, []))),
        "measurementTechnique": _unique_terms(map(_technique_term, values.get(SDRF_ACQUISITION_METHOD, []))),
    }
    return {field: value for field, value in fields.items() if value}


def _aggregate_ages(stages):
    """Developmental stages with the ages of one unit folded into one range."""
    ranges, aggregated = {}, []
    for stage in stages:
        if stage.get("@type") != "QuantitativeValue":
            aggregated.append(stage)
        elif (unit := stage["unitText"]) not in ranges:
            ranges[unit] = dict(stage)
        else:
            ranges[unit]["minValue"] = min(ranges[unit]["minValue"], stage["minValue"])
            ranges[unit]["maxValue"] = max(ranges[unit]["maxValue"], stage["maxValue"])
    return aggregated + list(ranges.values())


def _sample_collection(pxd_id, sample_fields, instruments):
    """The dataset's samples: their number and the values they have between them.

    `identifier` is what the samples' isBasisFor names, which the portal looks them up by.
    """
    aggregate = {"@type": "Sample", "additionalType": "ExperimentalRunSample"}
    for field in ("anatomicalStructure", "cellType", "developmentalStage", "instrument"):
        terms = (instruments if field == "instrument" else []) + [
            term for fields in sample_fields for term in fields.get(field, [])
        ]
        if terms := _unique_terms(terms):
            aggregate[field] = _aggregate_ages(terms) if field == "developmentalStage" else terms
    if sexes := _unique([sex for fields in sample_fields for sex in fields.get("sex", [])]):
        aggregate["sex"] = sexes
    return {
        "@type": "SampleCollection",
        "identifier": pxd_id,
        "numberOfItems": {"@type": "QuantitativeValue", "value": len(sample_fields), "unitText": "sample"},
        "aggregateElement": aggregate,
    }


def _sample_records(dataset_doc, samples, sample_fields, techniques, files_by_name):
    """One Sample record per SDRF source name, which isBasisFor points at its dataset."""
    pxd_id = dataset_doc["_id"]
    is_basis_for = {"@type": "Dataset", "identifier": pxd_id, "url": dataset_doc["url"]}
    if dataset_doc.get("name"):
        is_basis_for["name"] = dataset_doc["name"]
    records, used_ids = [], set()
    for (source_name, values), fields in zip(samples.items(), sample_fields):
        # Source names are only unique within a dataset; the hub lowercases _ids.
        slug = base = ID_UNSAFE.sub("_", source_name).strip("_")[:150] or "sample"
        count = 1
        while slug.casefold() in used_ids:
            count += 1
            slug = f"{base}_{count}"
        used_ids.add(slug.casefold())
        record = {
            "_id": f"{pxd_id}_samples_{slug}",
            "@type": "Sample",
            "additionalType": "ExperimentalRunSample",
            "identifier": f"{pxd_id}_sample_{slug}",
            "name": f"{dataset_doc.get('name') or pxd_id} ({source_name})",
            "url": dataset_doc["url"],
            "isBasisFor": dict(is_basis_for),
            "includedInDataCatalog": dict(dataset_doc["includedInDataCatalog"]),
        }
        for field in ("conditionsOfAccess", "license", "usageInfo", "datePublished", "dateModified"):
            if field in dataset_doc:
                record[field] = dataset_doc[field]
        record.update(fields)
        if "sex" in record and len(record["sex"]) == 1:
            record["sex"] = record["sex"][0]
        record["measurementTechnique"] = _unique_terms(
            [dict(term) for term in techniques] + fields.get("measurementTechnique", [])
        )
        distribution = []
        for file_name in values.get(SDRF_DATA_FILE, []):
            download = {"@type": "DataDownload", "name": file_name}
            if url := files_by_name.get(file_name):
                download["contentUrl"] = url
            distribution.append(download)
        if distribution:
            record["distribution"] = distribution
        records.append(record)
    return records


def _parse_records(dataset):
    """The dataset's Dataset record followed by a Sample record per SDRF sample."""
    samples = _sdrf_samples(dataset)
    result = _parse_dataset(dataset)
    if not result:
        return []
    files = result.get("distribution", [])
    if len(files) > MAX_FILES:
        logger.info("%s lists %d files, keeping the first %d", result["_id"], len(files), MAX_FILES)
        result["distribution"] = files[:MAX_FILES]
    if not samples:
        return [result]
    dataset_species = {_organism_key(term["name"]): term for term in result.get("species", [])}
    techniques = list(result.get("measurementTechnique", []))
    sample_fields = [_sample_fields(values, dataset_species) for values in samples.values()]
    instruments = list(result.get("sample", {}).get("instrument", []))
    result["sample"] = _sample_collection(result["_id"], sample_fields, instruments)
    # Organisms, diseases and acquisition methods are dataset fields, not sample aggregate ones.
    for field in ("species", "healthCondition", "measurementTechnique"):
        key = _organism_key if field == "species" else str.casefold
        known = {key(term.get("name", "")) for term in result.get(field, [])}
        for term in _unique_terms(term for fields in sample_fields for term in fields.get(field, [])):
            if key(term["name"]) not in known:
                known.add(key(term["name"]))
                # The hub resolves a dataset's organisms by name.
                new_term = {"@type": "DefinedTerm", "name": term["name"]} if field == "species" else dict(term)
                result[field] = result.get(field, []) + [new_term]
    # From the whole list: a sample's file can be one the record no longer lists.
    files_by_name = {}
    for download in files:
        if download.get("name"):
            files_by_name.setdefault(download["name"], download["contentUrl"])
    return [result] + _sample_records(result, samples, sample_fields, techniques, files_by_name)


def _parse_dataset(dataset):
    """Parse a single PROXI dataset record into an NDE-schema document."""
    result = {}
    result["@type"] = "Dataset"

    # ── Identifiers ──────────────────────────────────────────────────
    identifiers = dataset.get("identifiers", [])
    pxd_id = _get_term(identifiers, "ProteomeXchange accession number")
    if not pxd_id:
        return None

    result["_id"] = pxd_id
    # The hosting repository's own accession (MSV…, JPST…, IPX…).
    repository_ids = [
        repository_id
        for term_name in REPOSITORY_ID_TERMS
        if (repository_id := _get_term(identifiers, term_name))
    ]
    result["identifier"] = [pxd_id, *repository_ids] if repository_ids else pxd_id

    doi = _get_term(identifiers, "Digital Object Identifier (DOI)")
    if doi:
        result["doi"] = doi

    version = _get_term(identifiers, "ProteomeXchange accession number version number")

    # ── Name & Description ───────────────────────────────────────────
    name = dataset.get("title")
    description = dataset.get("description")

    # ── Authors (from contacts) ──────────────────────────────────────
    contacts = dataset.get("contacts", [])
    authors = _parse_authors_from_contacts(contacts)

    # ── Species ──────────────────────────────────────────────────────
    species_list = []
    for sp in dataset.get("species", []):
        terms = sp.get("terms", [])
        sci_name = _get_term(terms, "taxonomy: scientific name")
        tax_id = _get_term(terms, "taxonomy: NCBI TaxID")
        if sci_name:
            species_obj = {"@type": "DefinedTerm", "name": sci_name}
            if tax_id:
                species_obj["identifier"] = f"taxonomy:{TAXID_PREFIX.sub('', tax_id)}"
            species_list.append(species_obj)

    # ── Instruments (PSI-MS terms) ───────────────────────────────────
    instruments = []
    for inst in dataset.get("instruments", []):
        if inst_name := inst.get("name"):
            instrument = {"@type": "DefinedTerm", "name": inst_name}
            if (accession := str(inst.get("accession") or "")).startswith("MS:"):
                instrument["identifier"] = accession
                instrument["url"] = f"http://purl.obolibrary.org/obo/{accession.replace(':', '_')}"
            instruments.append(instrument)

    # ── Keywords (submitter and curator keywords, project tags) ──────
    keywords = []
    for kw in dataset.get("keywords", []):
        if kw.get("name") in KEYWORD_TERMS:
            keywords.extend(_split_keywords(kw.get("value")))

    # ── Citations (from publications) ────────────────────────────────
    # A PubMed ID goes to `pmids`, which the hub's citations stage turns into a
    # full citation; a DOI-only paper stays a DOI stub, which that stage also
    # resolves. "Publication pending" and "no manuscript" groups carry neither.
    citations = []
    pmids = []
    for pub in dataset.get("publications", []):
        terms = pub.get("terms", [])
        pmid = _get_term(terms, "PubMed identifier")
        pub_doi = _get_term(terms, "Digital Object Identifier (DOI)")
        if pmid and pmid.isdigit():
            pmids.append(pmid)
        elif pub_doi and pub_doi != doi:  # exclude the dataset's own DOI
            citations.append({"@type": "ScholarlyArticle", "doi": pub_doi})

    # ── Dataset Origins (reanalysis relationships) ─────────────────────
    # A reanalysis ("Data derived from previous dataset") names its parent with
    # a sibling term; "Original data" marks a first-hand submission.
    is_based_on = []
    is_related_to = []
    for origin in dataset.get("datasetOrigins", []):
        terms = origin.get("terms", [])
        if _has_term(terms, "Original data") or not (parent := _parent_dataset(terms)):
            continue
        if _has_term(terms, "Data derived from previous dataset"):
            is_based_on.append(parent)
        else:
            is_related_to.append(parent)

    # ── sdPublisher (hosting repository + its dataset page) ──────────
    summary = dataset.get("datasetSummary") or {}
    hosting_repo = summary.get("hostingRepository")

    links = dataset.get("fullDatasetLinks", [])
    repository_url = next((url for term_name in DATASET_URI_TERMS if (url := _get_term(links, term_name))), None)
    ftp_location = _get_term(links, "Dataset FTP location")

    # ── Dates ────────────────────────────────────────────────────────
    date_published = _published_date(dataset, summary.get("announceDate"))

    history = _get_latest_history(dataset)

    date_created = _identifier_date(dataset)

    revision_date = history.get("revisionDate")
    submission_date = history.get("submissionDate")
    date_modified = _parse_date(revision_date) if revision_date else _parse_date(submission_date)

    # ── Distribution (from datasetFiles) ─────────────────────────────
    # The term name is the file's role ("Associated raw file URI"), not its name.
    distributions = []
    for df in dataset.get("datasetFiles", []):
        if not (df_value := str(df.get("value") or "").strip()):
            continue
        dist = {"@type": "DataDownload", "contentUrl": df_value}
        if file_name := df_value.rstrip("/").rsplit("/", 1)[-1]:
            dist["name"] = file_name
        if df_name := df.get("name"):
            dist["description"] = df_name.removesuffix(" URI")
        distributions.append(dist)
    # MassIVE and jPOST datasets list no files, only the dataset's FTP folder.
    if not distributions and ftp_location:
        distributions.append(
            {"@type": "DataDownload", "contentUrl": ftp_location, "description": "Dataset FTP location"}
        )

    # ══ Fallbacks from datasetHistory (only when primary is missing) ═
    if not name:
        name = history.get("title")

    if not authors:
        primary_submitter = history.get("primarySubmitter")
        if primary_submitter:
            authors = [{"@type": "Person", "name": primary_submitter}]

    if not species_list:
        hist_species = history.get("species")
        if hist_species:
            species_list = [{"@type": "DefinedTerm", "name": hist_species}]

    if not instruments:
        hist_instrument = history.get("instrument")
        if hist_instrument:
            instruments = [{"@type": "DefinedTerm", "name": hist_instrument}]

    if not keywords:
        keywords = _parse_keywords_from_keyword_list(history.get("keywordList"))
    keywords = _unique(keywords)

    if not version:
        hist_version = history.get("revisionNumber")
        if hist_version:
            version = str(hist_version)

    if not citations and not pmids:
        hist_pub = history.get("publication")
        if hist_pub:
            pmids, citations = _parse_citations_from_html(hist_pub, doi)

    # ══ Build final result ═══════════════════════════════════════════
    if name:
        result["name"] = name
    if description:
        result["description"] = description
    if authors:
        result["author"] = authors
    if species_list:
        result["species"] = species_list
    if instruments:
        result["sample"] = {"@type": "Sample", "instrument": instruments}
    if keywords:
        result["keywords"] = keywords
    if citations:
        result["citation"] = citations
    if pmids := _unique(pmids):
        result["pmids"] = ",".join(pmids)
    if distributions:
        result["distribution"] = distributions
    if is_based_on:
        result["isBasedOn"] = is_based_on
    if is_related_to:
        result["isRelatedTo"] = is_related_to
    if date_published:
        result["datePublished"] = date_published
    if date_created:
        result["dateCreated"] = date_created
    if date_modified:
        result["dateModified"] = date_modified

    # sdPublisher
    if hosting_repo:
        sd_publisher = {"@type": "DataCatalog", "name": hosting_repo}
        if repository_url:
            sd_publisher["url"] = repository_url
        result["sdPublisher"] = sd_publisher

    dataset_url = repository_url or GET_DATASET_URL.format(pxd_id)
    result["url"] = dataset_url

    # includedInDataCatalog
    result["includedInDataCatalog"] = {
        "name": "ProteomeXchange",
        "archivedAt": dataset_url,
        "@type": "DataCatalog",
        "url": "https://www.proteomexchange.org/",
        "versionDate": datetime.date.today().isoformat(),
    }

    # Static fields applied to every record
    result["conditionsOfAccess"] = "Open"
    result["license"] = "https://www.proteomexchange.org/pxcollaborativeagreement_2024.pdf"
    result["usageInfo"] = {
        "@type": "CreativeWork",
        "url": "https://www.proteomexchange.org/docs/reprocessed_guidelines_px.pdf",
    }
    result["topicCategory"] = [
        {
            "@type": "DefinedTerm",
            "url": "http://edamontology.org/topic_0121",
            "name": "Proteomics",
            "inDefinedTermSet": "EDAM",
        },
        {
            "@type": "DefinedTerm",
            "url": "http://edamontology.org/topic_0123",
            "name": "Protein properties",
            "inDefinedTermSet": "EDAM",
        },
    ]
    result["measurementTechnique"] = [
        {
            "@type": "DefinedTerm",
            "url": "http://purl.obolibrary.org/obo/MMO_0000534",
            "name": "Mass spectrometry",
            "inDefinedTermSet": "MMO",
        },
    ]

    result["@type"] = "Dataset"

    # Remove any keys with None values
    return {k: v for k, v in result.items() if v is not None}


class ProteomeXchange(NDEDatabase):
    SQL_DB = "proteomexchange.db"
    EXPIRE = datetime.timedelta(days=30)

    def _get_all_pxd_ids(self, session):
        """Fetch all PXD identifiers from the listing endpoint in a single request."""
        url = f"{PROXI_BASE}/datasets?pageSize=100000&resultType=full"
        logger.info("Fetching all dataset IDs from listing endpoint")

        response = session.get(url, timeout=600)
        response.raise_for_status()
        data = response.json()

        datasets = data.get("datasets", [])
        pxd_ids = []
        for row in datasets:
            if isinstance(row, list) and row:
                pxd_ids.append(row[0])  # First column is dataset identifier

        result_set = data.get("result_set", {})
        total = result_set.get("n_available_rows", "?")
        logger.info("Collected %s PXD IDs (total available: %s)", len(pxd_ids), total)
        return pxd_ids

    def _fetch_dataset(self, session, pxd_id):
        """Fetch a single dataset from the individual PROXI endpoint, with its SDRF tables."""
        url = f"{PROXI_BASE}/datasets/{pxd_id}"
        response = session.get(url, params={"resultType": "extended"}, timeout=120)
        response.raise_for_status()
        return response.json()

    def _expire_cache(self):
        """Date the cache as expired, so that a later run in the same container starts over."""
        con = sqlite3.connect(os.path.join(self.path, self.SQL_DB))
        con.execute("UPDATE metadata SET date = '1970-01-01' WHERE name = 'date_created'")
        con.commit()
        con.close()

    def load_cache(self):
        """Download all ProteomeXchange datasets and yield (_id, json_str) tuples for the cache."""
        session = _get_session()

        pxd_ids = self._get_all_pxd_ids(session)
        logger.info("Starting individual dataset fetches for %s datasets", len(pxd_ids))

        count = 0
        pending = pxd_ids
        failed = {}
        # Records that came with another dataset's history or SDRF tables, without those parts.
        reduced = {}
        for attempt in range(REASK_PASSES + 1):
            if attempt:
                logger.info("Asking again for %s datasets in %s s", len(pending), REASK_WAIT)
                time.sleep(REASK_WAIT)
            failed = {}
            for pxd_id in pending:
                try:
                    dataset = self._fetch_dataset(session, pxd_id)
                    if not _is_own_record(dataset, pxd_id):
                        raise ValueError("the answer is not this dataset's record")
                    foreign = []
                    if not _has_own_history(dataset, pxd_id):
                        dataset.pop("datasetHistory")
                        foreign.append("history")
                    if not _has_own_sdrf(dataset, pxd_id):
                        dataset.pop("sdrf_metadata")
                        foreign.append("SDRF tables")
                    record = json.dumps(_compact_sdrf(dataset))
                    if foreign:
                        reduced[pxd_id] = (record, " and ".join(foreign))
                        raise ValueError(f"the answer has another dataset's {reduced[pxd_id][1]}")
                except Exception as e:
                    failed[pxd_id] = e
                    continue
                reduced.pop(pxd_id, None)
                yield (pxd_id, record)
                count += 1
                if count % 500 == 0:
                    logger.info("Cached %s / %s records (to ask again: %s)", count, len(pxd_ids), len(failed))
            pending = list(failed)
            if not pending:
                break

        errors = 0
        for pxd_id, error in failed.items():
            if pxd_id in reduced:
                record, dropped = reduced[pxd_id]
                logger.warning("Keeping %s without its %s: %s", pxd_id, dropped, error)
                yield (pxd_id, record)
                count += 1
            else:
                errors += 1
                logger.error("Error fetching %s: %s", pxd_id, error)

        logger.info("Finished loading cache. Total cached: %s, Errors: %s", count, errors)
        if errors > MAX_MISSING * len(pxd_ids):
            # Raising discards this crawl's file, and the hub keeps the last one.
            self._expire_cache()
            raise RuntimeError(f"{errors} of the {len(pxd_ids)} listed datasets gave no record")

    def parse(self, records):
        """Parse cached records into NDE-schema Dataset documents and their Sample documents."""
        count = 0
        samples = 0
        errors = 0
        for record in records:
            pxd_id = record[0]
            try:
                parsed = _parse_records(json.loads(record[1]))
            except Exception as e:
                errors += 1
                logger.error("Error parsing %s: %s", pxd_id, e)
                continue
            if parsed:
                yield from parsed
                count += 1
                samples += len(parsed) - 1
                if count % 500 == 0:
                    logger.info("Parsed %s datasets and %s samples (errors: %s)", count, samples, errors)

        logger.info("Finished parsing. Total datasets: %s, Samples: %s, Errors: %s", count, samples, errors)
