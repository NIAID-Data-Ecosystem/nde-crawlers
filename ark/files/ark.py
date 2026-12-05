#!/usr/bin/env python3
from __future__ import annotations

import calendar
import datetime
import logging
import re
from typing import Any, Dict, Generator, List, Optional
from urllib.parse import urlparse

import pandas as pd
import requests
import synapseclient
from api_secret import SYNAPSE_TOKEN
from synapseclient import Synapse

# Synapse table containing ARK datasets
ARK_DATASETS_TABLE = "syn68554562"
ARK_PORTAL_DATASET_URL = "https://arkportal.synapse.org/Explore/Datasets/DetailsPage?id={syn_id}"
SYNAPSE_OBJECT_URL = "https://www.synapse.org/Synapse:{syn_id}"
ARK_CATALOG = {
    "@type": "DataCatalog",
    "name": "SAGE Arthritis and Autoimmune and Related Diseases Knowledge Portal (SAGE ARK Portal)",
    "url": "https://arkportal.synapse.org/",
}
DBGAP_CATALOG = {
    "@type": "DataCatalog",
    "name": "NCBI Database of Genotypes and Phenotypes (NCBI dbGaP)",
    "url": "https://www.ncbi.nlm.nih.gov/gap/",
}
# Repositories of the accessions in a dataset's `associatedAccession` annotation ("dbgap:phs003417.v2.p1").
ACCESSION_PREFIXES = {
    "dbgap": (DBGAP_CATALOG, "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id={value}"),
}

# NIH grant numbers in the acknowledgement statements: "UH2-AR067676", "UM2- AR067678"
# (with a stray space) and full project numbers with an application type, "5P50AR080593".
GRANT_ID = re.compile(r"\b(\d?[A-Z][A-Z0-9]{2})\s*(-?)\s*([A-Z]{2}\d{6})\b")

# Diagnosis values that say nothing about the dataset, kept out of keywords.
PLACEHOLDER_DIAGNOSES = {"unknown", "not applicable", "not specified"}

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

CONDITIONS_OF_ACCESS = {
    "released": "Restricted",
    "under peer review": "Embargoed",
    "unreleased": "Embargoed",
    "test": "Test",
    "deprecated": "Deprecated",
}

TOPIC_CATEGORY_MAPPING = {
    "genomics": {
        "name": "Genomics",
        "identifier": "topic_0622",
        "url": "http://edamontology.org/topic_0622",
        "inDefinedTermSet": "EDAM",
    },
    "proteomics": {
        "name": "Proteomics",
        "identifier": "topic_0121",
        "url": "http://edamontology.org/topic_0121",
        "inDefinedTermSet": "EDAM",
    },
    "transcriptomics": {
        "name": "Transcriptomics",
        "identifier": "topic_3308",
        "url": "http://edamontology.org/topic_3308",
        "inDefinedTermSet": "EDAM",
    },
    "epigenomics": {
        "name": "Epigenomics",
        "identifier": "topic_3173",
        "url": "http://edamontology.org/topic_3173",
        "inDefinedTermSet": "EDAM",
    },
}

DIAGNOSIS_TERMS = {
    # "control": {
    #     "identifier": "C61299",
    #     "inDefinedTermSet": "NCIT",
    #     "isCurated": False,
    #     "name": "control",
    #     "url": "http://purl.obolibrary.org/obo/NCIT_C61299",
    #     "alternateName": ["Control Group"],
    # },
    "sle": {
        "@type": "DefinedTerm",
        "identifier": "0007915",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "systemic lupus erythematosus",
        "url": "http://purl.obolibrary.org/obo/MONDO_0007915",
        "alternateName": ["SLE", "lupus erythematosus, systemic"],
    },
    "ra": {
        "@type": "DefinedTerm",
        "identifier": "0008383",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "rheumatoid arthritis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0008383",
        "alternateName": ["RA", "rheumatoid arthritis (disease)"],
    },
    "vitiligo": {
        "@type": "DefinedTerm",
        "identifier": "0008661",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "vitiligo",
        "url": "http://purl.obolibrary.org/obo/MONDO_0008661",
        "alternateName": ["vitiligo (disease)"],
    },
    "dermatomyositis": {
        "@type": "DefinedTerm",
        "identifier": "0016367",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "dermatomyositis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0016367",
        "alternateName": ["dermatomyositis (disease)"],
    },
    "pso": {
        "@type": "DefinedTerm",
        "identifier": "0005083",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "psoriasis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0005083",
        "alternateName": ["PSO", "psoriasis (disease)"],
    },
    # Datasets spell psoriasis out as well as abbreviating it.
    "psoriasis": {
        "@type": "DefinedTerm",
        "identifier": "0005083",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "psoriasis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0005083",
        "alternateName": ["PSO", "psoriasis (disease)"],
    },
    "psa": {
        "@type": "DefinedTerm",
        "identifier": "0011849",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "psoriatic arthritis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0011849",
        "alternateName": ["PSA", "arthritis, psoriatic", "psoriatic arthropathy"],
    },
    "scleroderma": {
        "@type": "DefinedTerm",
        "identifier": "0019340",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "scleroderma",
        "url": "http://purl.obolibrary.org/obo/MONDO_0019340",
        "alternateName": ["systemic sclerosis", "systemic scleroderma"],
    },
    "sjd": {
        "@type": "DefinedTerm",
        "identifier": "0010030",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "Sjogren syndrome",
        "url": "http://purl.obolibrary.org/obo/MONDO_0010030",
        "alternateName": ["SJD", "Sjögren's syndrome", "Sjogren's syndrome"],
    },
    "ln": {
        "@type": "DefinedTerm",
        "identifier": "0005556",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "lupus nephritis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0005556",
        "alternateName": ["LN", "nephritis, lupus"],
    },
    "cle": {
        "@type": "DefinedTerm",
        "identifier": "0005282",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "cutaneous lupus erythematosus",
        "url": "http://purl.obolibrary.org/obo/MONDO_0005282",
        "alternateName": ["CLE", "lupus erythematosus, cutaneous"],
    },
    "oa": {
        "@type": "DefinedTerm",
        "identifier": "0005178",
        "inDefinedTermSet": "MONDO",
        "isCurated": False,
        "name": "osteoarthritis",
        "url": "http://purl.obolibrary.org/obo/MONDO_0005178",
        "alternateName": ["OA", "osteoarthritis (disease)", "arthrosis"],
    },
}

IDENTIFIER_BASE_URLS = (
    (
        "dbGapAccession",
        "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id={value}",
    ),
    ("ImmPortAccession", "https://www.immport.org/resources/study/{value}"),
)


def ms_timestamp_to_date(value: Any) -> Optional[str]:
    """Convert a millisecond Unix timestamp into YYYY-MM-DD."""
    try:
        if value is None or pd.isna(value):
            return None
        return datetime.datetime.fromtimestamp(int(value) / 1000).strftime("%Y-%m-%d")
    except Exception:
        return None


def ark_release_date(value: Any) -> Optional[str]:
    """The last day of the month an ARK release ("2024.06.R1") names, e.g. "2024-06-30"."""
    match = re.fullmatch(r"\s*(\d{4})\.(\d{1,2})\.R\d+\s*", str(value or ""))
    if not match:
        return None
    year, month = int(match.group(1)), int(match.group(2))
    if not 1 <= month <= 12:
        return None
    return datetime.date(year, month, calendar.monthrange(year, month)[1]).isoformat()


def format_size(size_bytes: Any) -> Optional[str]:
    """A file size in bytes as text with a decimal unit, e.g. 1754012023 -> "1.75 GB"."""
    try:
        size = float(size_bytes)
    except (TypeError, ValueError):
        return None
    if pd.isna(size) or size <= 0:
        return None
    for unit in ("bytes", "KB", "MB", "GB", "TB", "PB"):
        if size < 1000 or unit == "PB":
            break
        size /= 1000
    if unit == "bytes":
        return f"{int(size)} bytes"
    return f"{size:.2f}".rstrip("0").rstrip(".") + f" {unit}"


def build_distribution_entries(
    syn: Synapse,
    dataset_id: str,
    fallback_date: Optional[str] = None,
) -> List[Dict[str, Any]]:
    """Collect DataDownload entries for each file in a Synapse Dataset."""
    # Every ARK dataset table checked has the file name and size columns, but a
    # table without them should still give its files, as before.
    queries = (
        f"SELECT id, name, fileFormat, dataFileSizeBytes, modifiedOn, createdOn FROM {dataset_id}",
        f"SELECT id, fileFormat, modifiedOn, createdOn FROM {dataset_id}",
    )
    df = None
    for query in queries:
        try:
            df = syn.tableQuery(query).asDataFrame()
            break
        except Exception as error:
            logger.warning("Failed to load distribution items for %s (%s): %s", dataset_id, query, error)
    if df is None:
        return []

    distribution: List[Dict[str, Any]] = []
    for _, file_row in df.iterrows():
        file_id = file_row.get("id")
        if not file_id or pd.isna(file_id):
            continue

        content_url = SYNAPSE_OBJECT_URL.format(syn_id=str(file_id).strip())

        file_format = file_row.get("fileFormat")
        encoding_format = None
        if file_format and not pd.isna(file_format):
            encoding_format = str(file_format).strip()

        date_modified = ms_timestamp_to_date(file_row.get("modifiedOn"))
        if not date_modified:
            date_modified = ms_timestamp_to_date(file_row.get("createdOn")) or fallback_date

        if not date_modified:
            continue

        entry: Dict[str, Any] = {
            "@type": "DataDownload",
            "contentUrl": content_url,
            "dateModified": date_modified,
        }
        file_name = file_row.get("name")
        if file_name and not pd.isna(file_name) and str(file_name).strip():
            entry["name"] = str(file_name).strip()
        if encoding_format:
            entry["encodingFormat"] = encoding_format
        if content_size := format_size(file_row.get("dataFileSizeBytes")):
            entry["contentSize"] = content_size
        distribution.append(entry)

    return distribution


def extract_grant_ids(credit_text: str) -> List[Dict[str, str]]:
    """
    Extract NIH grant IDs from acknowledgment/credit text.

    Args:
        credit_text: The acknowledgment statement containing grant information

    Returns:
        List of funding objects with identifier field containing grant IDs
    """
    if not credit_text:
        return []

    # Grant IDs as written, without the stray spaces: "UH2- AR067688" -> "UH2-AR067688".
    matches = ["".join(parts) for parts in GRANT_ID.findall(credit_text)]

    if not matches:
        return []

    # Remove duplicates while preserving order
    unique_grants = list(dict.fromkeys(matches))

    # Return as list of funding objects
    return [{"@type": "MonetaryGrant", "identifier": grant_id} for grant_id in unique_grants]


def get_synapse_client(auth_token: Optional[str] = None) -> Synapse:
    """Initialize and login to Synapse client."""
    syn = synapseclient.Synapse()
    token = auth_token or SYNAPSE_TOKEN
    if token:
        syn.login(authToken=token)
    else:
        syn.login()
    return syn


def fetch_publication_details(syn: Synapse, pub_syn_id: str) -> Optional[Dict]:
    """Fetch publication metadata from Synapse."""
    try:
        annotations = syn.get_annotations(pub_syn_id)

        pmid = annotations.get("PMID", [None])[0] if annotations.get("PMID") else None
        # ARK writes PMIDs as "PMID:38862501"; the hub's citations stage drops anything but the number.
        if pmid and isinstance(pmid, str):
            pmid = re.sub(r"(?i)^\s*(pubmed|pmid)\s*:\s*", "", pmid).strip()
        if pmid and not pd.isna(pmid):
            # If PMID exists, return only the PMID (util handles the rest)
            return {"@type": "CreativeWork", "pmids": str(pmid)}

        # If no PMID, parse publication details as normal
        pub: Dict[str, Any] = {"@type": "ScholarlyArticle", "identifier": pub_syn_id}

        doi = annotations.get("DOI", [None])[0] if annotations.get("DOI") else None
        if doi and not pd.isna(doi):
            pub["doi"] = doi

        url = annotations.get("URL", [None])[0] if annotations.get("URL") else None
        if url and not pd.isna(url):
            pub["url"] = url

        title = annotations.get("title", [None])[0] if annotations.get("title") else None
        if title and not pd.isna(title):
            pub["name"] = title

        return pub
    except Exception as error:
        logger.warning("Failed to load publication %s: %s", pub_syn_id, error)
        return None


def fetch_wiki_content(syn: Synapse, entity_id: str, wiki_id: Optional[str] = None) -> Optional[str]:
    """Fetch wiki markdown content from Synapse."""
    try:
        wiki = syn.getWiki(entity_id, wiki_id) if wiki_id else syn.getWiki(entity_id)
        return wiki.get("markdown")
    except synapseclient.core.exceptions.SynapseHTTPError as error:
        if error.response.status_code == 404:
            return None
        logger.warning("Failed to load wiki %s/%s: %s", entity_id, wiki_id, error)
        return None
    except Exception as error:
        logger.warning("Failed to load wiki %s/%s: %s", entity_id, wiki_id, error)
        return None


def fetch_formatted_citation(doi: str, style: str = "nature", language: str = "en-US") -> Optional[str]:
    """Retrieve a formatted citation string for a given DOI."""
    if not doi:
        return None

    params = {"doi": doi, "style": style, "lang": language}
    try:
        response = requests.get("https://citation.doi.org/format", params=params, timeout=10)
    except requests.RequestException as error:
        logger.warning("Failed to fetch formatted citation for %s: %s", doi, error)
        return None

    if not response.ok:
        logger.warning(
            "Failed to fetch formatted citation for %s: HTTP %s", doi, response.status_code
        )
        return None

    citation = response.text.strip()
    return citation or None


def inject_citation_into_credit_text(credit_text: str, citation: str) -> str:
    """Insert the citation after the standard acknowledgement statement."""
    if not citation or citation in credit_text:
        return credit_text

    anchor = (
        "**As a condition of use for this data, you MUST include this acknowledgement "
        "statement in publications as an attribution to the AMP RA/SLE funders and data contributors**"
    )

    if anchor in credit_text:
        return credit_text.replace(anchor, f"{anchor}\n{citation}", 1)

    # Fallback: prepend citation if anchor statement unavailable
    return f"{citation}\n\n{credit_text}" if credit_text else citation


def row_values(row: pd.Series, column: str) -> List[str]:
    """A view column's non-empty values, whether the cell holds one value or a list."""
    value = row.get(column)
    if value is None:
        return []
    items = value if isinstance(value, (list, tuple, pd.Series)) else [value]
    return [str(item).strip() for item in items if item is not None and not pd.isna(item) and str(item).strip()]


def code_repository(url: str) -> Dict[str, str]:
    """A related code repository, named by its owner/repository path on GitHub-style hosts."""
    parsed = urlparse(url)
    parts = [part for part in parsed.path.split("/") if part]
    name = "/".join(parts[:2]) if len(parts) >= 2 else url
    return {"@type": "ComputationalTool", "name": name, "url": url}


def related_accessions(entity: Any) -> List[Dict[str, Any]]:
    """The external accessions in the dataset's `associatedAccession` annotation, as related datasets."""
    try:
        values = entity.annotations.get("associatedAccession") or []
    except AttributeError:
        return []
    related = []
    for value in values if isinstance(values, (list, tuple)) else [values]:
        prefix, _, accession = str(value).strip().partition(":")
        if not accession or prefix.lower() not in ACCESSION_PREFIXES:
            continue
        catalog, url_template = ACCESSION_PREFIXES[prefix.lower()]
        related.append(
            {
                "@type": "CreativeWork",
                "identifier": accession,
                "url": url_template.format(value=accession),
                "includedInDataCatalog": dict(catalog),
            }
        )
    return related


def process_dataset_row(syn: Synapse, row: pd.Series, dataset_names: Optional[Dict[str, str]] = None) -> Dict:
    """Convert a Synapse table row to NDE format.

    `dataset_names` maps the view's dataset IDs to their names, to name the
    datasets a dataset is based on.
    """
    syn_id = row["id"]
    logger.info("Processing ARK dataset %s", syn_id)

    try:
        # Get entity details for additional metadata
        entity = syn.get(syn_id, downloadFile=False)
    except Exception as error:
        logger.error("Failed to get entity %s: %s", syn_id, error)
        raise

    digits_only_id = re.sub(r"\D", "", str(syn_id))

    doc: Dict = {
        "_id": f'ark_{syn_id}',
        "identifier": syn_id,
        "url": ARK_PORTAL_DATASET_URL.format(syn_id=digits_only_id),
        # Assigned fields from mapping
    "license": "https://arkportal.synapse.org/Data%20Access",
    # The data use terms; the old data-use-certificate address now redirects to the data access request guide.
    "usageInfo": {
        "@type": "CreativeWork",
        "name": "Data Use & Acknowledgment",
        "url": "https://help.arkportal.org/help/data-use-acknowledgment",
    },
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "SAGE Arthritis and Autoimmune and Related Diseases Knowledge Portal (SAGE ARK Portal)",
            "url": "https://arkportal.synapse.org/",
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": ARK_PORTAL_DATASET_URL.format(syn_id=digits_only_id),
        },
        "@type": "Dataset",
    }

    # Add name if present
    name = row.get("name")
    if name and not pd.isna(name) and str(name).strip():
        doc["name"] = str(name).strip()

    # Add description if present
    description = row.get("description")
    if description and not pd.isna(description) and str(description).strip():
        doc["description"] = str(description).strip()

    # Add dates if present (convert from Unix timestamp in milliseconds to YYYY-MM-DD)
    date_created = ms_timestamp_to_date(row.get("createdOn"))
    if date_created:
        doc["dateCreated"] = date_created

    date_modified = ms_timestamp_to_date(row.get("modifiedOn"))
    if date_modified:
        doc["dateModified"] = date_modified

    # ARKRelease names the portal release a dataset first came out in ("2024.06.R1").
    # It is month-precise, so it is dated the last day of that month. Older datasets
    # carry a version ("1.0", "2.0") instead, which is not a date.
    if release_date := ark_release_date(row.get("ARKRelease")):
        doc["datePublished"] = release_date

    # Add program as author (Organization type)
    program = row.get("program")
    if program and not pd.isna(program) and str(program).strip():
        doc["author"] = {
            "@type": "Organization",
            "name": str(program).strip(),
        }

    # Conditions of access (mapped from datasetStatus)
    status = row.get("datasetStatus")
    if status and not pd.isna(status):
        mapped = CONDITIONS_OF_ACCESS.get(str(status).lower())
        if mapped:
            doc["conditionsOfAccess"] = mapped
        # A redacted dataset has been withdrawn, e.g. syn63912719, superseded by
        # separate RA and SLE datasets.
        if str(status).lower() == "redacted":
            doc["creativeWorkStatus"] = "Retired"

    # Keywords
    keywords: List[str] = []
    dataset_type = row.get("datasetType")
    if dataset_type and not pd.isna(dataset_type) and str(dataset_type).strip():
        keywords.append(str(dataset_type).strip())

    data_subtype = row.get("dataSubtype")
    if data_subtype and not pd.isna(data_subtype) and str(data_subtype).strip():
        keywords.append(str(data_subtype).strip())

    # Measurement techniques (assay + dataType)
    measurement_values: List[str] = []

    assay = row.get("assay")
    if assay is not None:
        if isinstance(assay, (list, tuple, pd.Series)):
            for item in assay:
                if item is not None and not pd.isna(item) and str(item).strip():
                    measurement_values.append(str(item).strip())
        elif not pd.isna(assay) and str(assay).strip():
            measurement_values.append(str(assay).strip())

    data_type = row.get("dataType")
    if data_type is not None:
        if isinstance(data_type, (list, tuple, pd.Series)):
            for item in data_type:
                if item is not None and not pd.isna(item) and str(item).strip():
                    measurement_values.append(str(item).strip())
        elif not pd.isna(data_type) and str(data_type).strip():
            measurement_values.append(str(data_type).strip())

    # The library preparation kit ("10x Chromium 3 GEX", "CEL-Seq2"), as given. The
    # hub's measurement-technique lookup can map the frequent ones later.
    measurement_values.extend(row_values(row, "libraryPrepMethod"))

    # Remove duplicates while preserving order
    measurement = list(dict.fromkeys(measurement_values))
    if len(measurement) > 0:
        doc["measurementTechnique"] = [{"@type": "DefinedTerm", "name": value} for value in measurement]

    # Topic categories based on measurement techniques
    topic_categories: List[Dict] = []
    for value in measurement_values:
        normalized = value.lower().strip()
        if normalized in TOPIC_CATEGORY_MAPPING:
            topic_term = TOPIC_CATEGORY_MAPPING[normalized].copy()
            topic_term["@type"] = "DefinedTerm"
            topic_categories.append(topic_term)

    # Remove duplicates based on identifier while preserving order
    seen_identifiers = set()
    unique_topics = []
    for topic in topic_categories:
        if topic["identifier"] not in seen_identifiers:
            seen_identifiers.add(topic["identifier"])
            unique_topics.append(topic)

    if len(unique_topics) > 0:
        doc["topicCategory"] = unique_topics

    # Sample/biospecimen information
    biospecimen_type_values: List[str] = []
    biospecimen_type = row.get("biospecimenType")
    if biospecimen_type is not None:
        if isinstance(biospecimen_type, (list, tuple, pd.Series)):
            for item in biospecimen_type:
                if item is not None and not pd.isna(item) and str(item).strip():
                    biospecimen_type_values.append(str(item).strip())
        elif not pd.isna(biospecimen_type) and str(biospecimen_type).strip():
            biospecimen_type_values.append(str(biospecimen_type).strip())

    biospecimen_subtype_values: List[str] = []
    biospecimen_subtype = row.get("biospecimenSubtype")
    if biospecimen_subtype is not None:
        if isinstance(biospecimen_subtype, (list, tuple, pd.Series)):
            for item in biospecimen_subtype:
                if item is not None and not pd.isna(item) and str(item).strip():
                    biospecimen_subtype_values.append(str(item).strip())
        elif not pd.isna(biospecimen_subtype) and str(biospecimen_subtype).strip():
            biospecimen_subtype_values.append(str(biospecimen_subtype).strip())

    sample_components: Dict[str, Any] = {}
    if len(biospecimen_type_values) > 0:
        sample_components["anatomicalStructure"] = [
            {"@type": "DefinedTerm", "name": value}
            for value in dict.fromkeys(biospecimen_type_values)
        ]
    if len(biospecimen_subtype_values) > 0:
        sample_components["sampleType"] = [
            {"@type": "DefinedTerm", "name": value}
            for value in dict.fromkeys(biospecimen_subtype_values)
        ]
    if sample_components:
        doc["sample"] = {"@type": "Sample", **sample_components}

    # Health conditions from diagnosis
    diagnosis = row.get("diagnosis")
    diagnosis_values: List[str] = []
    if diagnosis is not None:
        if isinstance(diagnosis, (list, tuple, pd.Series)):
            for item in diagnosis:
                if item is not None and not pd.isna(item) and str(item).strip():
                    diagnosis_values.append(str(item).strip())
        elif not pd.isna(diagnosis) and str(diagnosis).strip():
            diagnosis_values.append(str(diagnosis).strip())

    health_condition: List[Dict] = []
    for value in diagnosis_values:
        normalized = value.strip()
        # "At-Risk RA" is not an official diagnosis, add to keywords
        if normalized.lower() == "at-risk ra":
            keywords.append(normalized)
            continue
        if normalized.lower() in PLACEHOLDER_DIAGNOSES:
            continue
        lookup = DIAGNOSIS_TERMS.get(normalized.lower())
        if lookup:
            health_condition.append(lookup)
        else:
            # Unknown diagnosis terms go to keywords
            keywords.append(normalized)
    if len(health_condition) > 0:
        doc["healthCondition"] = health_condition

    # Species (the hub's terms stage standardizes the name)
    species_values = row_values(row, "species")
    if species_values:
        doc["species"] = [{"@type": "DefinedTerm", "name": value} for value in dict.fromkeys(species_values)]

    # DOI
    doi = row.get("doi")
    if doi and not pd.isna(doi) and str(doi).strip():
        doc["doi"] = str(doi).strip()

    # Credit/acknowledgment statement
    acknowledgment_ref = row.get("acknowledgmentStatement")
    if acknowledgment_ref and not pd.isna(acknowledgment_ref) and str(acknowledgment_ref).strip() and hasattr(entity, "parentId"):
        credit_text = fetch_wiki_content(syn, entity.parentId, str(acknowledgment_ref).split("/")[-1])
        if credit_text:
            doi_value = doc.get("doi")
            citation = fetch_formatted_citation(doi_value) if doi_value else None
            if citation:
                credit_text = inject_citation_into_credit_text(credit_text, citation)
            doc["creditText"] = credit_text
            # Extract grant IDs from credit text and add to funding
            funding_list = extract_grant_ids(credit_text)
            if funding_list:
                doc["funding"] = funding_list
        else:
            doc["creditText"] = SYNAPSE_OBJECT_URL.format(
                syn_id=f"{entity.parentId}/wiki/{str(acknowledgment_ref).split('/')[-1]}"
            )

    # Publications (citation field)
    publication_syn_id = row.get("publicationSynID")
    pub_syn_ids: List[str] = []
    if publication_syn_id is not None:
        if isinstance(publication_syn_id, (list, tuple, pd.Series)):
            for item in publication_syn_id:
                if item is not None and not pd.isna(item) and str(item).strip():
                    pub_syn_ids.append(str(item).strip())
        elif not pd.isna(publication_syn_id) and str(publication_syn_id).strip():
            pub_syn_ids.append(str(publication_syn_id).strip())

    publications: List[Dict] = []
    pmids: List[str] = []
    for pub_syn_id in pub_syn_ids:
        pub_details = fetch_publication_details(syn, pub_syn_id)
        if pub_details:
            # Check if this publication has a PMID
            if "pmids" in pub_details:
                pmids.append(pub_details["pmids"])
            else:
                # No PMID, add full publication details to citation
                publications.append(pub_details)

    # Add PMIDs to document if any were found
    if len(pmids) == 1:
        doc["pmids"] = pmids[0]
    elif len(pmids) > 1:
        doc["pmids"] = ", ".join(pmids)

    # Add citation for publications without PMIDs
    if len(publications) > 0:
        doc["citation"] = publications

    # Associated code repositories (isRelatedTo with ComputationalTool type)
    code_url = row.get("associatedCodeURL")
    code_urls: List[str] = []
    if code_url is not None:
        if isinstance(code_url, (list, tuple, pd.Series)):
            for item in code_url:
                if item is not None and not pd.isna(item) and str(item).strip():
                    code_urls.append(str(item).strip())
        elif not pd.isna(code_url) and str(code_url).strip():
            code_urls.append(str(code_url).strip())

    # A name and url let the portal show the repository and the index search it.
    related = [code_repository(url) for url in dict.fromkeys(code_urls)]
    related.extend(related_accessions(entity))
    if len(related) > 0:
        doc["isRelatedTo"] = related

    # The ARK datasets a dataset (all of them publication datasets) takes its data from
    based_on = []
    for dataset_id in dict.fromkeys(row_values(row, "associatedDataset")):
        # A CreativeWork reference, the shape SRA uses for its BioProject links.
        reference = {
            "@type": "CreativeWork",
            "identifier": dataset_id,
            "url": ARK_PORTAL_DATASET_URL.format(syn_id=re.sub(r"\D", "", dataset_id)),
            "includedInDataCatalog": dict(ARK_CATALOG),
        }
        if dataset_name := (dataset_names or {}).get(dataset_id):
            reference["name"] = dataset_name
        based_on.append(reference)
    if based_on:
        doc["isBasedOn"] = based_on

    # Identifiers (dbGap, ImmPort)
    additional_identifiers: List[str] = []
    for key, template in IDENTIFIER_BASE_URLS:
        value = row.get(key)
        if value and not pd.isna(value) and str(value).strip():
            additional_identifiers.append(str(value).strip())
    if len(additional_identifiers) > 0:
        identifier_values = [doc["identifier"]] + additional_identifiers
        # Remove duplicates while preserving order
        doc["identifier"] = list(dict.fromkeys(identifier_values))

    # Add keywords
    if len(keywords) > 0:
        doc["keywords"] = sorted(set(keywords))

    fallback_date = doc.get("dateModified") or doc.get("dateCreated")
    distribution_entries = build_distribution_entries(syn, syn_id, fallback_date)
    if distribution_entries:
        doc["distribution"] = distribution_entries

    return doc


def parse(
    auth_token: Optional[str] = None,
) -> Generator[Dict, None, None]:
    """
    Fetch and parse ARK datasets from Synapse.

    Args:
        auth_token: Synapse authentication token. If not provided, uses SYNAPSE_TOKEN from api_secret.

    Yields:
        Parsed dataset documents in NDE format.
    """
    syn = get_synapse_client(auth_token)

    # Query all datasets that are not depricated or test
    query = f"SELECT * FROM {ARK_DATASETS_TABLE} WHERE datasetStatus NOT IN ('deprecated', 'test')"

    logger.info("Querying ARK datasets: %s", query)

    try:
        result = syn.tableQuery(query)
        df = result.asDataFrame()
    except Exception as error:
        logger.error("Failed to query ARK datasets: %s", error)
        return

    logger.info("Found %d datasets", len(df))

    dataset_names = {
        str(dataset_id): str(name).strip()
        for dataset_id, name in zip(df["id"], df["name"])
        if not pd.isna(name) and str(name).strip()
    }

    processed = 0
    for _, row in df.iterrows():
        try:
            dataset_doc = process_dataset_row(syn, row, dataset_names)
            processed += 1

            # Yield the dataset record
            yield dataset_doc

        except Exception as error:
            logger.error("Failed to process dataset %s: %s", row.get("id", "unknown"), error, exc_info=True)
            continue

    logger.info("Finished parsing %d ARK datasets", processed)


if __name__ == "__main__":
    # Example usage
    for record in parse():
        import json
        with open("ark_datasets_output.jsonl", "a") as out_file:
            out_file.write(f"{json.dumps(record)}\n")
