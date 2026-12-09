import datetime
import logging
import math
import re

import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")


_BROWSE_CACHE = {}

PORTAL = "https://portal.hubmapconsortium.org/browse"

HOMO_SAPIENS = {
    "@type": "DefinedTerm",
    "identifier": "9606",
    "inDefinedTermSet": "UniProt",
    "url": "https://www.uniprot.org/taxonomy/9606",
    "originalName": "homo sapiens",
    "isCurated": True,
    "curatedBy": {
        "@type": "SoftwareApplication",
        "name": "PubTator",
        "url": "https://www.ncbi.nlm.nih.gov/research/pubtator/api.html",
        "dateModified": "2023-10-05",
    },
    "name": "Homo sapiens",
    "commonName": "Human",
    "displayName": "Human | Homo sapiens",
    "alternateName": [
        "Human",
        "Homo sapiens Linnaeus, 1758",
        "human",
        "Home sapiens",
        "Homo sampiens",
        "Homo sapeins",
        "Homo sapian",
        "Homo sapians",
        "Homo sapien",
        "Homo sapience",
        "Homo sapiense",
        "Homo sapients",
        "Homo sapines",
        "Homo spaiens",
        "Homo spiens",
        "Humo sapiens",
    ],
    "classification": "host",
}

# The portal's landing-page JSON-LD gives every dataset this license and funder.
LICENSE = "https://creativecommons.org/licenses/by/4.0/"
FUNDER = {"@type": "Organization", "name": "NIH Common Fund", "identifier": "https://ror.org/001d55x84"}

# Protected datasets hold human sequence data, requested through dbGaP.
CONDITIONS_OF_ACCESS = {"public": "Open", "protected": "Restricted"}

PROTOCOLS_IO = {"@type": "DataCatalog", "name": "protocols.io", "url": "https://www.protocols.io/"}
SRA = {
    "@type": "DataCatalog",
    "name": "NCBI Sequence Read Archive (NCBI SRA)",
    "url": "https://www.ncbi.nlm.nih.gov/sra/",
}

DOI = re.compile(r"10\.\d{4,9}/[^\s\"<>]+")
ORCID = re.compile(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]")
DATE = re.compile(r"\d{4}-\d{2}-\d{2}")

# Donor clinical data groups that NDE records as health conditions.
CONDITION_GROUPS = {"medical history", "mechanism of injury"}
MECHANISM_OF_INJURY = "mechanism of injury"
# A mechanism of injury ("Blunt injury", "Cardiovascular") is recorded as MONDO's injury,
# with the mechanism itself as the originalName.
INJURY = {
    "@type": "DefinedTerm",
    "name": "injury",
    "identifier": "MONDO:0021178",
    "inDefinedTermSet": "MONDO",
    "url": "http://purl.obolibrary.org/obo/MONDO_0021178",
}
# OBI's protocol, the additionalType of the protocols a dataset or sample is based on.
PROTOCOL_TYPE = {
    "@type": "DefinedTerm",
    "name": "protocol",
    "identifier": "OBI:0000272",
    "inDefinedTermSet": "OBI",
    "url": "http://purl.obolibrary.org/obo/OBI_0000272",
}

SEARCH_API = "https://search.api.hubmapconsortium.org/v3/portal/search"
ENTITY_API = "https://entity.api.hubmapconsortium.org/entities/{}"
# Repositories in a processed dataset's provenance that ingest or validate the upload rather than analyze it.
INGEST_REPOSITORIES = {"ingest-pipeline", "ingest-validation-tools"}
# A metadata key holding a protocol DOI: preparation_protocol_doi, library_construction_protocols_io_doi, ...
PROTOCOL_KEY = re.compile(r"protocols?(_io)?_doi$")
GITHUB_REPOSITORY = re.compile(r"https?://github\.com/+([^/\s]+)/([^/\s]+?)(?:\.git)?/*")
# An antibody's imaging channel or dye ("Channel:0:1", "Cycle2_CH2", "C12", "Alexaflour 488", "AF488", "9_Cy3",
# "Cy3 (mouse)") rather than its target.
CHANNEL_LABEL = re.compile(
    r"channel|cycle\s*\d|^ch\s*\d|^c\d+$|alexa|fluor|(?<![a-z])af\s*\d{3}|(?<![a-z])cy\d|dylight|\batto\b|\bfitc\b",
    re.IGNORECASE,
)
ANTIBODY_WORDS = re.compile(r"^anti[-\s]+|\s*antibody$", re.IGNORECASE)
# An empty cell in a lab's antibodies file: "NA", "N/A", "#NA", "none".
PANEL_PLACEHOLDER = re.compile(r"#?n/?a|none|null|-+", re.IGNORECASE)
# The hgnc_symbol column holds a gene symbol ("PTPRC") in most panels, and HGNC ids in some
# ("HGNC:8759", "HGNC:1675, HGNC:1673").
HGNC_IDS = re.compile(r"(?:HGNC:\s*\d+[\s,;]*)+", re.IGNORECASE)
# A panel row for a reagent or stain rather than a protein target ("Biotin", WGA, a lectin membrane stain).
NOT_A_PROTEIN = re.compile(r"biotin|wga|dapi|hoechst(?:\s*\d+)?|draq\d|dsdna|blank\s*\d*|empty", re.IGNORECASE)
# A UniProtKB accession, as https://www.uniprot.org/help/accession_numbers gives its format.
UNIPROT_ACCESSION = re.compile(r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?")


def format_size(size_bytes):
    """A byte count as text with a decimal unit, e.g. 1754012023 -> "1.75 GB"; None unless a positive number."""
    try:
        size = float(size_bytes)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(size) or size <= 0:
        return None
    for unit in ("bytes", "KB", "MB", "GB", "TB", "PB"):
        if size < 1000 or unit == "PB":
            break
        size /= 1000
    if unit == "bytes":
        return f"{int(size)} bytes"
    return f"{size:.2f}".rstrip("0").rstrip(".") + f" {unit}"


def _date(timestamp):
    """A HuBMAP millisecond timestamp as an ISO date."""
    return datetime.datetime.fromtimestamp(timestamp / 1000, datetime.timezone.utc).strftime("%Y-%m-%d")


def _ensure_list(value):
    if value in (None, ""):
        return []
    if isinstance(value, list):
        return value
    return [value]


def _first_scalar(value):
    for entry in _ensure_list(value):
        if entry in (None, ""):
            continue
        if isinstance(entry, str):
            entry = entry.strip()
            if not entry:
                continue
        return entry
    return None


def _is_unknown_text(value):
    if value in (None, ""):
        return True
    if not isinstance(value, str):
        return False
    return value.strip().casefold() == "unknown"


def _first_text(value):
    """Return the first non-empty, non-'Unknown' scalar text value."""
    text = _first_scalar(value)
    if isinstance(text, str):
        text = text.strip()
        if not text or _is_unknown_text(text):
            return None
        return text
    if _is_unknown_text(text):
        return None
    return text


def _fetch_browse_json(entity_type, uuid, timeout=20):
    cache_key = (entity_type, uuid)
    if cache_key in _BROWSE_CACHE:
        return _BROWSE_CACHE[cache_key]

    url = f"https://portal.hubmapconsortium.org/browse/{entity_type}/{uuid}.json"
    try:
        resp = requests.get(url, headers={"Accept": "application/json"}, timeout=timeout)
        if resp.status_code != 200:
            _BROWSE_CACHE[cache_key] = None
            return None
        payload = resp.json()
        _BROWSE_CACHE[cache_key] = payload
        return payload
    except Exception:
        _BROWSE_CACHE[cache_key] = None
        return None


def _search_entity_ids(entity_type, page_size=5000):
    """uuids of every current (latest revision, no sub_status) entity of `entity_type`.

    A single search returns at most 10,000 hits, so this pages with search_after.
    """
    url = SEARCH_API
    payload = {
        "query": {
            "bool": {
                "must_not": [
                    {"exists": {"field": "next_revision_uuid"}},
                    {"exists": {"field": "sub_status"}},
                ],
                "filter": [{"term": {"entity_type.keyword": entity_type}}],
            }
        },
        "_source": False,
        "size": page_size,
        "sort": [{"uuid.keyword": "asc"}],
    }
    ids = []
    while True:
        resp = requests.post(url, json=payload, timeout=60)
        resp.raise_for_status()
        hits = resp.json()["hits"]["hits"]
        ids.extend(hit["_id"] for hit in hits)
        if len(hits) < page_size:
            return ids
        payload["search_after"] = hits[-1]["sort"]


def _search_sources(entity_type, fields):
    """The `fields` of every current entity of `entity_type`. There are only dozens of Collections and Publications."""
    payload = {
        "query": {
            "bool": {
                "must_not": [{"exists": {"field": "next_revision_uuid"}}],
                "filter": [{"term": {"entity_type.keyword": entity_type}}],
            }
        },
        "_source": fields,
        "size": 10000,
    }
    resp = requests.post(SEARCH_API, json=payload, timeout=120)
    resp.raise_for_status()
    return [hit["_source"] for hit in resp.json()["hits"]["hits"]]


def get_collections():
    """The HuBMAP Collections each dataset is part of, as isPartOf entries, by dataset uuid."""
    by_dataset = {}
    for collection in _search_sources("Collection", ["uuid", "hubmap_id", "title", "registered_doi", "datasets.uuid"]):
        if not (uuid := collection.get("uuid")):
            continue
        entry = {
            "@type": "CreativeWork",
            "identifier": collection.get("hubmap_id") or uuid,
            "url": f"{PORTAL}/collection/{uuid}",
        }
        if title := _first_text(collection.get("title")):
            entry["name"] = title
        if doi := DOI.search(str(collection.get("registered_doi") or "")):
            entry["doi"] = doi.group()
        for dataset in _ensure_list(collection.get("datasets")):
            if isinstance(dataset, dict) and dataset.get("uuid"):
                by_dataset.setdefault(dataset["uuid"], []).append(entry)
    logger.info("Collections: %s datasets are in one", len(by_dataset))
    return by_dataset


def get_publications():
    """The publications HuBMAP registered against the datasets they used, as citations, by dataset uuid."""
    by_dataset = {}
    fields = ["uuid", "title", "publication_doi", "publication_url", "immediate_ancestor_ids"]
    for publication in _search_sources("Publication", fields):
        citation = {"@type": "ScholarlyArticle"}
        if title := _first_text(publication.get("title")):
            citation["name"] = title
        if doi := DOI.search(str(publication.get("publication_doi") or "")):
            citation["doi"] = doi.group().rstrip(".,;")
            citation["url"] = f"https://doi.org/{citation['doi']}"
        elif url := _first_text(publication.get("publication_url")):
            citation["url"] = url
        if len(citation) == 1:
            continue
        for dataset_uuid in _ensure_list(publication.get("immediate_ancestor_ids")):
            by_dataset.setdefault(dataset_uuid, []).append(citation)
    logger.info("Publications: %s datasets are cited", len(by_dataset))
    return by_dataset


def _panel_text(value):
    """A cell of a lab's antibodies file as text, or "" when it's empty or a placeholder ("NA", "N/A")."""
    text = str(_first_text(value) or "").strip()
    return "" if PANEL_PLACEHOLDER.fullmatch(text) else text


def _antibody_variables(uuid):
    """'<target> protein abundance' for each antibody in a dataset's panel, from the entity API.

    The target is the lab's antibody name; else its channel, when that names the target rather than a
    dye or channel number; else the gene symbol; else the UniProt accession. Only a well-formed
    accession is linked to UniProt. Rows with neither a name nor an accession, and reagent or stain
    rows ("Biotin", "DAPI"), are skipped.
    """
    try:
        resp = requests.get(ENTITY_API.format(uuid), timeout=60)
        resp.raise_for_status()
        antibodies = resp.json().get("antibodies") or []
    except (requests.RequestException, ValueError) as error:
        logger.warning("No antibody panel for dataset %s: %s", uuid, error)
        return []
    variables = {}
    for antibody in _ensure_list(antibodies):
        if not isinstance(antibody, dict):
            continue
        accession = re.split(r"[\s,;]+", _panel_text(antibody.get("uniprot_accession_number")))[0]
        if not UNIPROT_ACCESSION.fullmatch(accession):
            accession = ""
        target = ANTIBODY_WORDS.sub("", _panel_text(antibody.get("antibody_name"))).strip()
        channel = _panel_text(antibody.get("channel_id"))
        if not target and not CHANNEL_LABEL.search(channel):
            target = channel
        symbol = _panel_text(antibody.get("hgnc_symbol"))
        if not target and not HGNC_IDS.fullmatch(symbol):
            target = symbol
        target = target or accession
        if not target or NOT_A_PROTEIN.fullmatch(target):
            continue
        variable = {"@type": "DefinedTerm", "name": f"{target} protein abundance"}
        if accession:
            variable["identifier"] = accession
            variable["inDefinedTermSet"] = "UniProt"
            variable["url"] = f"https://www.uniprot.org/uniprotkb/{accession}"
        variables.setdefault(variable["name"].casefold(), variable)
    return list(variables.values())


def _pipelines(metadata):
    """The analysis pipelines a processed dataset was made with, one per repository, from its ingest provenance.

    HuBMAP's own ingest and validation tooling is left out; raw datasets list only that.
    """
    if metadata.get("processing") != "processed":
        return []
    ingest_metadata = metadata.get("ingest_metadata") if isinstance(metadata.get("ingest_metadata"), dict) else {}
    pipelines = {}
    for step in _ensure_list(ingest_metadata.get("dag_provenance_list")):
        if not isinstance(step, dict) or not (match := GITHUB_REPOSITORY.fullmatch(str(step.get("origin") or ""))):
            continue
        owner, name = match.groups()
        if name in INGEST_REPOSITORIES:
            continue
        repository = f"https://github.com/{owner}/{name}"
        pipeline = pipelines.setdefault(
            repository.casefold(), {"@type": "SoftwareSourceCode", "name": name, "codeRepository": repository}
        )
        if "version" not in pipeline and (version := _first_text(step.get("version")) or _first_text(step.get("hash"))):
            pipeline["version"] = str(version)
    return list(pipelines.values())


def get_ids():
    logger.info("Getting datasets")
    ids = _search_entity_ids("Dataset")
    logger.info("Total datasets: %s", len(ids))
    count = 0
    datasets = []
    for id in ids:
        count += 1
        if count % 50 == 0:
            logger.info("Retrieved %s out of %s datasets", count, len(ids))
        dataset = requests.get(
            f"https://portal.hubmapconsortium.org/browse/dataset/{id}.json",
            headers={"Accept": "application/json"},
            timeout=30,
        )
        datasets.append(dataset.json())
    logger.info("Retrieved %s out of %s datasets", count, len(ids))
    return datasets


def get_sample_ids():
    logger.info("Getting samples")
    ids = _search_entity_ids("Sample")
    logger.info("Total samples: %s", len(ids))
    return ids


def _build_donor_description(donor_mapped):
    if not isinstance(donor_mapped, dict) or not donor_mapped:
        return None

    parts = []
    age_value = _first_scalar(donor_mapped.get("age_value"))
    age_unit = _first_scalar(donor_mapped.get("age_unit"))
    if age_value is not None and age_unit:
        parts.append(f"{age_value} {age_unit} old")

    race_value = _first_text(donor_mapped.get("race"))
    if race_value is not None:
        parts.append(str(race_value))

    sex_value = _first_text(donor_mapped.get("sex"))
    if sex_value is not None:
        parts.append(str(sex_value))

    cause_of_death = _first_text(donor_mapped.get("cause_of_death"))
    if cause_of_death is not None:
        parts.append(str(cause_of_death))

    mechanism_of_injury = _first_text(donor_mapped.get("mechanism_of_injury"))
    if mechanism_of_injury is not None:
        parts.append(str(mechanism_of_injury))

    text = ", ".join([p for p in parts if p])
    return text or None


# Sample metadata keys that are IDs or bookkeeping, or are already mapped (description, notes).
_SKIPPED_METADATA_KEYS = {
    "description",
    "sample_description",
    "sampleDescription",
    "notes",
    "metadata_schema_id",
    "entity_type",
    "sample_category",
    "HubmapId",
    "source_lab_id",
    "donor",
    "PPID",
    "tma_id",
    "tis_code",
    "LobeHasMultipleProcessingTypes",
}
_PLACEHOLDER_VALUES = {"", "na", "n/a", "nan", "none", "null", "unknown"}


def _metadata_properties(sample_metadata):
    """(key, value) pairs from a sample's `metadata`, with each `<x>_value`/`<x>_unit` pair joined into `<x>`."""
    if not isinstance(sample_metadata, dict):
        return []
    pairs = []
    for key, raw_value in sample_metadata.items():
        # Protocol DOIs are isBasedOn entries (_protocols).
        if key in _SKIPPED_METADATA_KEYS or key.endswith("_unit") or PROTOCOL_KEY.search(key):
            continue
        value = _first_scalar(raw_value)
        if value is None or str(value).strip().casefold() in _PLACEHOLDER_VALUES:
            continue
        if key.endswith("_value"):
            key = key[: -len("_value")]
            unit = _first_scalar(sample_metadata.get(f"{key}_unit"))
            if unit is not None and str(unit).strip().casefold() not in _PLACEHOLDER_VALUES:
                value = f"{value} {unit}"
        # snake_case, which the portal turns into column titles
        pairs.append((re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", key).lower(), str(value).strip()))
    return pairs


def _sample_text(metadata):
    """A sample's own (description, notes)."""
    sample_metadata = metadata.get("metadata")
    description = _first_text(metadata.get("description"))
    notes = None
    if isinstance(sample_metadata, dict):
        description = (
            description
            or _first_text(sample_metadata.get("description"))
            or _first_text(sample_metadata.get("sample_description"))
            or _first_text(sample_metadata.get("sampleDescription"))
        )
        notes = _first_text(sample_metadata.get("notes"))
    return description, notes


def _anatomical_structures(metadata):
    """Organ DefinedTerms from an entity's origin samples, de-duped in order."""
    organs = []
    for organ in _ensure_list(metadata.get("origin_samples_unique_mapped_organs")):
        organ_value = _first_scalar(organ)
        if organ_value:
            organs.append(organ_value)
    if not organs:
        for origin in _ensure_list(metadata.get("origin_samples")):
            if isinstance(origin, dict):
                organ_value = origin.get("mapped_organ") or origin.get("organ")
                organ_value = _first_scalar(organ_value)
                if organ_value:
                    organs.append(organ_value)

    seen = set()
    anatomical = []
    for organ in organs:
        key = str(organ).casefold()
        if key in seen:
            continue
        seen.add(key)
        anatomical.append({"@type": "DefinedTerm", "name": str(organ)})
    return anatomical


def _person(entry):
    """A contributor or contact (legacy `name`/`orcid_id` or current `display_name`/`orcid` keys) as a Person."""
    first, middle, last = (_first_text(entry.get(key)) for key in ("first_name", "middle_name_or_initial", "last_name"))
    author = {"@type": "Person"}
    if affiliation := _first_text(entry.get("affiliation")):
        author["affiliation"] = {"@type": "Organization", "name": affiliation}
    if first:
        author["givenName"] = f"{first} {middle}" if middle else first
    if last:
        author["familyName"] = last
    if name := _first_text(entry.get("name")) or _first_text(entry.get("display_name")) or " ".join(
        part for part in (first, last) if part
    ):
        author["name"] = name
    if orcid := ORCID.search(str(entry.get("orcid") or entry.get("orcid_id") or "")):
        author["identifier"] = orcid.group()
        author["url"] = f"https://orcid.org/{orcid.group()}"
    return author if len(author) > 1 else None


def _authors(metadata):
    """The contributors, then any contact who isn't one of them (contacts are mostly contributors too)."""
    authors = []
    seen = set()
    for entry in _ensure_list(metadata.get("contributors")) + _ensure_list(metadata.get("contacts")):
        if not isinstance(entry, dict) or not (author := _person(entry)):
            continue
        keys = {key for key in (author.get("identifier"), str(author.get("name", "")).casefold()) if key}
        if keys & seen:
            continue
        seen |= keys
        authors.append(author)
    return authors


def _protocols(dataset_metadata):
    """The protocol DOIs and links in a dataset's or sample's metadata (preparation_protocol_doi, ...)."""
    protocols = []
    seen = set()
    for key, values in (dataset_metadata if isinstance(dataset_metadata, dict) else {}).items():
        if not PROTOCOL_KEY.search(key):
            continue
        # "library_construction_protocols_io_doi" -> "Library construction protocol"
        label = re.sub(r"_?protocols?(_io)?_doi$", "", key).replace("_", " ").strip()
        name = f"{label[:1].upper()}{label[1:]} protocol" if label else "Protocol"
        for value in _ensure_list(values):
            value = str(value or "").strip()
            if doi := DOI.search(value):
                doi = doi.group().rstrip(".,;")
                work = {"@type": "CreativeWork", "name": name, "doi": doi, "url": f"https://doi.org/{doi}"}
            elif value.startswith("http"):
                work = {"@type": "CreativeWork", "name": name, "url": value}
            else:
                continue
            if (seen_key := work["url"].casefold()) in seen:
                continue
            seen.add(seen_key)
            if "protocols.io" in work["url"]:
                work["includedInDataCatalog"] = dict(PROTOCOLS_IO)
            work["additionalType"] = dict(PROTOCOL_TYPE)
            protocols.append(work)
    return protocols


def _dataset_links(entries, titles):
    """The Datasets among `entries` (immediate ancestors or descendants) as CreativeWork links."""
    links = []
    for entry in _ensure_list(entries):
        if not isinstance(entry, dict) or entry.get("entity_type") != "Dataset" or not entry.get("uuid"):
            continue
        uuid = entry["uuid"]
        link = {
            "@type": "CreativeWork",
            "identifier": entry.get("hubmap_id") or uuid,
            "url": f"{PORTAL}/dataset/{uuid}",
        }
        if name := titles.get(uuid) or entry.get("hubmap_id"):
            link["name"] = name
        if link not in links:
            links.append(link)
    return links


def _donor_conditions(donor):
    """The donor's medical history and mechanism of injury, with HuBMAP's SNOMED CT codes.

    The coded clinical data (`metadata.organ_donor_data` / `living_donor_data`) carry
    each term's code; `mapped_metadata` has the same terms as names only, and is used
    when a donor has no coded data.
    """
    if not isinstance(donor, dict):
        return []
    donor_metadata = donor.get("metadata") if isinstance(donor.get("metadata"), dict) else {}
    items = [
        item
        for key in ("organ_donor_data", "living_donor_data")
        for item in _ensure_list(donor_metadata.get(key))
        if isinstance(item, dict)
        and str(item.get("grouping_concept_preferred_term") or "").strip().casefold() in CONDITION_GROUPS
    ]
    if not items:
        mapped = donor.get("mapped_metadata") if isinstance(donor.get("mapped_metadata"), dict) else {}
        items = [{"preferred_term": name} for name in _ensure_list(mapped.get("medical_history"))] + [
            {"preferred_term": name, "grouping_concept_preferred_term": MECHANISM_OF_INJURY}
            for name in _ensure_list(mapped.get("mechanism_of_injury"))
        ]

    conditions = []
    seen = set()
    for item in items:
        name = _first_text(item.get("preferred_term")) or _first_text(item.get("data_value"))
        if not name or str(name).casefold() in seen:
            continue
        seen.add(str(name).casefold())
        if str(item.get("grouping_concept_preferred_term") or "").strip().casefold() == MECHANISM_OF_INJURY:
            conditions.append({**INJURY, "originalName": str(name)})
            continue
        term = {"@type": "DefinedTerm", "name": str(name)}
        code = str(item.get("code") or "").strip()
        vocabulary = str(item.get("sab") or "").strip()
        if code and vocabulary:
            term["identifier"] = code
            term["inDefinedTermSet"] = vocabulary
            if vocabulary == "SNOMEDCT_US" and code.isdigit():
                term["url"] = f"http://snomed.info/id/{code}"
        conditions.append(term)
    return conditions


def _index_source_samples(datasets):
    """Map each sample uuid to isBasisFor entries for the crawled Datasets that list it in `source_samples`."""
    datasets_by_sample = {}
    for metadata in datasets:
        if not isinstance(metadata, dict) or not (uuid := metadata.get("uuid")):
            continue
        entry = {
            "@type": "Dataset",
            "identifier": metadata.get("hubmap_id") or uuid,
            "url": f"https://portal.hubmapconsortium.org/browse/dataset/{uuid}",
        }
        if name := _first_text(metadata.get("title")) or metadata.get("hubmap_id"):
            entry["name"] = name
        for source in _ensure_list(metadata.get("source_samples")):
            if isinstance(source, dict) and source.get("uuid"):
                entries = datasets_by_sample.setdefault(source["uuid"], [])
                if entry not in entries:
                    entries.append(entry)
    return datasets_by_sample


def _build_sample_collection(metadata):
    """Flatten a Dataset's provenance into a SampleCollection of its source samples.

    HuBMAP chains Donor -> Organ -> Block -> Section/Suspension -> Dataset -> processed Dataset.
    `source_samples` is HuBMAP's resolution of that chain to the samples that were assayed, so it
    also covers processed datasets, and it is what numberOfItems counts. The organ and donor
    upstream of those samples are summarized in aggregateElement.
    """
    items = []
    sample_types = []
    seen_samples = set()
    seen_types = set()
    for source in _ensure_list(metadata.get("source_samples")):
        if not isinstance(source, dict) or not source.get("uuid") or source["uuid"] in seen_samples:
            continue
        seen_samples.add(source["uuid"])
        items.append(
            {
                "@type": "Sample",
                "identifier": source.get("hubmap_id") or source["uuid"],
                "url": f"https://portal.hubmapconsortium.org/browse/sample/{source['uuid']}",
            }
        )
        sample_category = _first_text(source.get("mapped_sample_category") or source.get("sample_category"))
        if sample_category and str(sample_category).casefold() not in seen_types:
            seen_types.add(str(sample_category).casefold())
            sample_types.append({"@type": "DefinedTerm", "name": str(sample_category)})

    aggregate = {"@type": "Sample", "additionalType": "ExperimentalRunSample"}
    donor = metadata.get("donor")
    donor_mapped = donor.get("mapped_metadata") if isinstance(donor, dict) else None
    if isinstance(donor_mapped, dict) and donor_mapped:
        sex_value = _first_text(donor_mapped.get("sex"))
        if sex_value:
            aggregate["sex"] = sex_value

        age_value = _first_scalar(donor_mapped.get("age_value"))
        age_unit = _first_scalar(donor_mapped.get("age_unit"))
        if age_value is not None and age_unit:
            aggregate["developmentalStage"] = {
                "@type": "QuantitativeValue",
                "value": age_value,
                "unitText": age_unit,
            }

        phenotypes = []
        race_value = _first_text(donor_mapped.get("race"))
        if race_value:
            phenotypes.append({"@type": "DefinedTerm", "name": str(race_value)})
        blood_type = _first_text(donor_mapped.get("abo_blood_group_system"))
        if blood_type:
            phenotypes.append({"@type": "DefinedTerm", "name": str(blood_type)})
        if phenotypes:
            aggregate["associatedPhenotype"] = phenotypes

    if sample_types:
        aggregate["sampleType"] = sample_types
    if anatomical := _anatomical_structures(metadata):
        aggregate["anatomicalStructure"] = anatomical

    collection = {"@type": "SampleCollection"}
    if items:
        collection["itemListElement"] = items
        collection["numberOfItems"] = {"@type": "QuantitativeValue", "value": len(items), "unitText": "sample"}
    if len(aggregate) > 2:
        collection["aggregateElement"] = aggregate
    return collection if len(collection) > 1 else None


def parse_samples(datasets_by_sample):
    # Only samples a crawled Dataset was assayed on become records; their upstream samples are folded in.
    sample_ids = [sid for sid in get_sample_ids() if sid in datasets_by_sample]
    logger.info("Assayed samples: %s", len(sample_ids))
    count = 0
    for sid in sample_ids:
        count += 1
        if count % 200 == 0:
            logger.info("Parsed %s out of %s samples", count, len(sample_ids))

        metadata = _fetch_browse_json("sample", sid, timeout=30)
        if not isinstance(metadata, dict):
            continue

        output = {
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Human Biomolecular Atlas Program (HuBMAP)",
                "url": "https://hubmapconsortium.org/",
                "versionDate": datetime.date.today().isoformat(),
            },
            "@type": "Sample",
        }

        if uuid := metadata.get("uuid"):
            output["_id"] = "HUBMAP_SAMPLE_" + uuid
            output["identifier"] = metadata.get("hubmap_id") or uuid
            output["url"] = f"https://portal.hubmapconsortium.org/browse/sample/{uuid}"
            output["includedInDataCatalog"]["archivedAt"] = output["url"]

        if name := metadata.get("hubmap_id"):
            output["name"] = name

        if created_timestamp := metadata.get("created_timestamp"):
            output["dateCreated"] = _date(created_timestamp)

        if last_modified_timestamp := metadata.get("last_modified_timestamp"):
            output["dateModified"] = _date(last_modified_timestamp)

        # The lab (TMC/RTI) that registered and prepared the sample.
        if group_name := _first_text(metadata.get("group_name")):
            output["author"] = [{"@type": "Organization", "name": group_name}]

        # Every HuBMAP donor is human.
        output["species"] = dict(HOMO_SAPIENS)

        if data_access_level := metadata.get("data_access_level"):
            output["isAccessibleForFree"] = data_access_level == "public"
            if conditions_of_access := CONDITIONS_OF_ACCESS.get(data_access_level):
                output["conditionsOfAccess"] = conditions_of_access

        sample_category = (
            metadata.get("mapped_sample_category")
            or metadata.get("sample_category")
            or metadata.get("display_subtype")
        )
        if sample_category:
            output["sampleType"] = [{"@type": "DefinedTerm", "name": str(sample_category)}]

        if anatomical := _anatomical_structures(metadata):
            output["anatomicalStructure"] = anatomical

        donor_desc = None
        donor = metadata.get("donor") if isinstance(metadata, dict) else None
        donor_mapped = donor.get("mapped_metadata", {}) if isinstance(donor, dict) else {}
        if isinstance(donor_mapped, dict) and donor_mapped:
            sex_value = _first_text(donor_mapped.get("sex"))
            if sex_value:
                output["sex"] = sex_value

            age_value = _first_scalar(donor_mapped.get("age_value"))
            age_unit = _first_scalar(donor_mapped.get("age_unit"))
            if age_value is not None and age_unit:
                output["developmentalStage"] = {
                    "@type": "QuantitativeValue",
                    "value": age_value,
                    "unitText": age_unit,
                }

            phenotypes = []
            race_value = _first_text(donor_mapped.get("race"))
            if race_value:
                phenotypes.append({"@type": "DefinedTerm", "name": str(race_value)})
            blood_type = _first_text(donor_mapped.get("abo_blood_group_system"))
            if blood_type:
                phenotypes.append({"@type": "DefinedTerm", "name": str(blood_type)})
            if phenotypes:
                output["associatedPhenotype"] = phenotypes

            if health_conditions := _donor_conditions(donor):
                output["healthCondition"] = health_conditions

            variable_measured = []
            if donor_mapped.get("body_mass_index_value") not in (None, ""):
                variable_measured.append(
                    {
                        "@type": "DefinedTerm",
                        "name": "Body mass index",
                        "url": "http://purl.obolibrary.org/obo/CMO_0000105",
                        "inDefinedTermSet": "CMO",
                    }
                )
            if donor_mapped.get("height_value") not in (None, ""):
                variable_measured.append(
                    {
                        "@type": "DefinedTerm",
                        "name": "Height",
                        "url": "http://purl.obolibrary.org/obo/CMO_0000106",
                        "inDefinedTermSet": "CMO",
                    }
                )
            if donor_mapped.get("weight_value") not in (None, ""):
                variable_measured.append(
                    {
                        "@type": "DefinedTerm",
                        "name": "Weight",
                        "url": "http://purl.obolibrary.org/obo/CMO_0000012",
                        "inDefinedTermSet": "CMO",
                    }
                )
            if _first_text(donor_mapped.get("cause_of_death")):
                variable_measured.append(
                    {
                        "@type": "DefinedTerm",
                        "name": "Cause of death",
                        "url": "http://purl.obolibrary.org/obo/NCIT_C81239",
                        "inDefinedTermSet": "NCIT",
                    }
                )
            if variable_measured:
                output["variableMeasured"] = variable_measured

            donor_desc = _build_donor_description(donor_mapped)

        sample_desc, notes = _sample_text(metadata)

        # TSV rule: description = "{sample.description} from {donor.description}" only when donor description is known.
        combined_desc = None
        if sample_desc and donor_desc:
            combined_desc = f"{sample_desc} from {donor_desc}"
        elif sample_desc:
            combined_desc = sample_desc
        elif donor_desc:
            combined_desc = donor_desc

        if notes:
            combined_desc = f"{combined_desc}. Notes: {notes}" if combined_desc else f"Notes: {notes}"

        # Upstream samples (organ, block, ...) aren't records of their own, so their descriptions, notes and
        # metadata are carried on each assayed sample, labelled with their sample category.
        upstream = []
        for ancestor in _ensure_list(metadata.get("ancestors")):
            if isinstance(ancestor, dict) and ancestor.get("entity_type") == "Sample" and ancestor.get("uuid"):
                ancestor_metadata = _fetch_browse_json("sample", ancestor["uuid"], timeout=30)
                if isinstance(ancestor_metadata, dict):
                    upstream.append(ancestor_metadata)

        # The procedure date, on the sample or the nearest upstream sample (organ metadata) that records it.
        for level_metadata in [metadata] + upstream:
            level_fields = level_metadata.get("metadata")
            procedure_date = _first_text(level_fields.get("procedure_date")) if isinstance(level_fields, dict) else None
            if procedure_date and DATE.match(str(procedure_date)):
                output["dateCollected"] = str(procedure_date)[:10]
                break

        seen_text = {text.rstrip(" .").casefold() for text in (sample_desc, notes) if text}
        for ancestor_metadata in upstream:
            ancestor_desc, ancestor_notes = _sample_text(ancestor_metadata)
            label = (
                ancestor_metadata.get("mapped_sample_category") or ancestor_metadata.get("sample_category") or "Sample"
            )
            for text, prefix in ((ancestor_desc, f"{label}: "), (ancestor_notes, f"{label} notes: ")):
                key = text.rstrip(" .").casefold() if text else None
                if key and key not in seen_text:
                    seen_text.add(key)
                    upstream_text = prefix + text.rstrip(" .")
                    combined_desc = f"{combined_desc.rstrip(' .')}. {upstream_text}" if combined_desc else upstream_text

        if combined_desc:
            output["description"] = combined_desc

        # The sample's own metadata keeps HuBMAP's keys; an upstream sample's is prefixed with its category
        # (block_storage_method). A key/value pair already listed isn't repeated.
        properties = []
        seen_properties = set()
        levels = [("", metadata)]
        for ancestor_metadata in upstream:
            category = ancestor_metadata.get("sample_category") or ancestor_metadata.get("mapped_sample_category")
            levels.append((f"{category or 'sample'}_".lower(), ancestor_metadata))
        for prefix, level_metadata in levels:
            for key, value in _metadata_properties(level_metadata.get("metadata")):
                if (key, value.casefold()) not in seen_properties:
                    seen_properties.add((key, value.casefold()))
                    property_id = key if key.startswith(prefix) else prefix + key  # not section_section_index_number
                    properties.append({"@type": "PropertyValue", "propertyID": property_id, "value": value})
        if properties:
            output["additionalProperty"] = properties

        # The preparation protocols of the sample and of the samples it was cut from.
        protocols = {}
        for _, level_metadata in levels:
            for protocol in _protocols(level_metadata.get("metadata")):
                protocols.setdefault(protocol["url"].casefold(), protocol)
        if protocols:
            output["isBasedOn"] = list(protocols.values())

        # Every record is an assayed sample. It isBasisFor each crawled Dataset that lists it in source_samples,
        # processed datasets included, which matches the Dataset's sample collection.
        output["additionalType"] = "ExperimentalRunSample"
        output["isBasisFor"] = datasets_by_sample[sid]

        yield output

    logger.info("Finished parsing %s samples", count)


def parse_datasets(datasets, collections=None, publications=None):
    # Titles of every crawled Dataset, to name the datasets a record is derived from or the basis for.
    titles = {
        metadata["uuid"]: title
        for metadata in datasets
        if isinstance(metadata, dict) and metadata.get("uuid") and (title := _first_text(metadata.get("title")))
    }
    count = 0
    for metadata in datasets:
        count += 1
        if count % 50 == 0:
            logger.info("Parsed %s out of %s datasets", count, len(datasets))

        output = {
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Human Biomolecular Atlas Program (HuBMAP)",
                "url": "https://hubmapconsortium.org/",
                "versionDate": datetime.date.today().isoformat(),
            },
            "@type": "Dataset",
            "species": dict(HOMO_SAPIENS),
            # Constants HuBMAP's own landing-page JSON-LD states for every dataset.
            "license": LICENSE,
            "funding": [{"@type": "MonetaryGrant", "funder": dict(FUNDER)}],
        }

        keywords = []
        anatomy_levels = sorted(
            (key for key in metadata if re.fullmatch(r"anatomy_\d+", key)), key=lambda key: int(key.split("_")[1])
        )
        for key in anatomy_levels:
            keywords.extend(term for term in _ensure_list(metadata.get(key)) if term)
        if display_subtype := metadata.get("display_subtype"):
            keywords.append(display_subtype)
        if keywords:
            output["keywords"] = list(dict.fromkeys(keywords))

        if author_list := _authors(metadata):
            output["author"] = author_list
        elif group_name := _first_text(metadata.get("group_name")):
            # Mostly processed datasets, which list no contributors: the lab that registered them.
            output["author"] = [{"@type": "Organization", "name": group_name}]

        # The Dataset creativeWorkStatus enum has no "Retracted"; Retired is the closest.
        if metadata.get("status") == "Retracted":
            output["creativeWorkStatus"] = "Retired"

        if created_timestamp := metadata.get("created_timestamp"):
            output["dateCreated"] = _date(created_timestamp)

        if data_access_level := metadata.get("data_access_level"):
            output["isAccessibleForFree"] = data_access_level == "public"
            if conditions_of_access := CONDITIONS_OF_ACCESS.get(data_access_level):
                output["conditionsOfAccess"] = conditions_of_access

        # The hub's measurementTechnique lookup is keyed by HuBMAP's assay type codes: the legacy
        # data_types, which only older datasets have, or soft_assaytype, which replaced it.
        technique = (
            _first_text(metadata.get("data_types"))
            or _first_text(metadata.get("soft_assaytype"))
            or _first_text(metadata.get("dataset_type"))
        )
        if technique:
            output["measurementTechnique"] = {"@type": "DefinedTerm", "name": str(technique)}

        if doi_url := metadata.get("doi_url"):
            output["doi"] = doi_url.removeprefix("https://doi.org/")

        if uuid := metadata.get("uuid"):
            url = f"https://portal.hubmapconsortium.org/browse/dataset/{uuid}"
            output["url"] = url
            output["includedInDataCatalog"]["archivedAt"] = url
            output["_id"] = "HUBMAP_" + uuid

        if files := metadata.get("files"):
            distribution_list = []
            for file in files:
                distribution_dict = {"@type": "DataDownload"}
                if file_description := file.get("description"):
                    distribution_dict["name"] = file_description
                # if edam_term := file.get('edam_term'):
                #     distribution_dict['encodingFormat'] = edam_term
                if mapped_description := file.get("mapped_description"):
                    if "name" in distribution_dict:
                        distribution_dict["description"] = mapped_description
                    else:
                        distribution_dict["name"] = mapped_description
                if rel_path := file.get("rel_path"):
                    distribution_dict["contentUrl"] = f"https://assets.hubmapconsortium.org/{uuid}/{rel_path}"
                # size is in bytes
                if size := format_size(file.get("size")):
                    distribution_dict["contentSize"] = size
                if file_type := file.get("type"):
                    if file_type != "unknown":
                        distribution_dict["encodingFormat"] = file_type
                if bool(distribution_dict):
                    distribution_list.append(distribution_dict)
            if len(distribution_list):
                output["distribution"] = distribution_list

        if hubmap_id := metadata.get("hubmap_id"):
            # Sample isBasisFor entries carry this identifier; the portal finds a Dataset's samples by it.
            output["identifier"] = hubmap_id
        # The title ("RNAseq data from the ovary (left) of a 30-year-old white female") is the name;
        # the lab's own description, when it gave one, is the description.
        if name := _first_text(metadata.get("title")) or hubmap_id:
            output["name"] = name
        if description := _first_text(metadata.get("description")) or _first_text(metadata.get("title")):
            output["description"] = description

        # `version` is deliberately not emitted: check_schema rejects it on every
        # record, so the HuBMAP dataset version is dropped here.

        if last_modified_timestamp := metadata.get("last_modified_timestamp"):
            output["dateModified"] = _date(last_modified_timestamp)

        if published_timestamp := metadata.get("published_timestamp"):
            output["datePublished"] = _date(published_timestamp)

        dataset_metadata = metadata.get("metadata") if isinstance(metadata.get("metadata"), dict) else {}

        # Preparation and other protocols, the analysis pipelines of a processed dataset, and the dataset it was
        # derived from.
        is_based_on = (
            _protocols(dataset_metadata)
            + _pipelines(metadata)
            + _dataset_links(metadata.get("immediate_ancestors"), titles)
        )
        if is_based_on:
            output["isBasedOn"] = is_based_on
        if is_basis_for := _dataset_links(metadata.get("immediate_descendants"), titles):
            output["isBasisFor"] = is_basis_for
        if is_part_of := (collections or {}).get(uuid):
            output["isPartOf"] = [dict(collection) for collection in is_part_of]
        if citations := (publications or {}).get(uuid):
            output["citation"] = [dict(citation) for citation in citations]

        # "RNA", "Protein", "Nucleic acid + protein"
        analyte_class = _first_text(metadata.get("analyte_class")) or _first_text(dataset_metadata.get("analyte_class"))
        analytes = [part.strip() for part in str(analyte_class or "").split(" + ") if part.strip()]
        if analytes:
            output["variableMeasured"] = [
                {"@type": "DefinedTerm", "name": f"{analyte[:1].upper()}{analyte[1:]}"} for analyte in analytes
            ]
        # The proteins a multiplexed imaging dataset's antibody panel targets. Autofluorescence datasets
        # ("Endogenous fluorophore") have an antibodies file too, of placeholder rows or another dataset's panel.
        has_panel = dataset_metadata.get("number_of_antibodies") or dataset_metadata.get("antibodies_path")
        measures_protein = not analytes or any(analyte.casefold() == "protein" for analyte in analytes)
        if uuid and has_panel and measures_protein:
            if antibody_variables := _antibody_variables(uuid):
                output["variableMeasured"] = output.get("variableMeasured", []) + antibody_variables

        # Protected (human sequence) data are requested through the dbGaP study, and deposited in SRA.
        if dbgap_study_url := _first_text(metadata.get("dbgap_study_url")):
            study = re.search(r"phs\d+", dbgap_study_url)
            output["usageInfo"] = {
                "@type": "CreativeWork",
                "name": f"dbGaP study {study.group()}" if study else "dbGaP study",
                "url": dbgap_study_url,
            }
        if sra_url := _first_text(metadata.get("dbgap_sra_experiment_url")):
            accession = sra_url.rstrip("/").rsplit("/", 1)[-1]
            output["isRelatedTo"] = [
                {
                    "@type": "CreativeWork",
                    "name": f"SRA experiment {accession}",
                    "identifier": accession,
                    "url": sra_url,
                    "includedInDataCatalog": dict(SRA),
                }
            ]

        # The Dataset lists its source samples directly (with a count) instead of leaving them to be
        # found through HuBMAP's Organ -> Block -> Section chain.
        if sample_collection := _build_sample_collection(metadata):
            output["sample"] = sample_collection

        yield output

    logger.info("Finished parsing %s datasets", count)


def parse():
    datasets = get_ids()
    yield from parse_datasets(datasets, get_collections(), get_publications())
    yield from parse_samples(_index_source_samples(datasets))
