import datetime
import json
import logging
import re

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

# The hosting repository's page for the dataset, PRIDE's first as before.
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
    "Panorama Public dataset identifier",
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
    # The hosting repository's own accession (MSV…, JPST…, IPX…). Panorama Public
    # gives its dataset URL here, which is not an identifier.
    repository_ids = [
        repository_id
        for term_name in REPOSITORY_ID_TERMS
        if (repository_id := _get_term(identifiers, term_name)) and not repository_id.startswith("http")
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
    announce_date = summary.get("announceDate")
    date_published = _parse_date(announce_date) if announce_date else None

    history = _get_latest_history(dataset)

    # The latest history entry never has identifierDate; the first ones do.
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
    # if version:
        # result["version"] = str(version)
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

    # URL: the hosting repository's dataset page, else ProteomeCentral's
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
        """Fetch a single dataset from the individual PROXI endpoint."""
        url = f"{PROXI_BASE}/datasets/{pxd_id}"
        response = session.get(url, timeout=60)
        response.raise_for_status()
        return response.json()

    def load_cache(self):
        """Download all ProteomeXchange datasets and yield (_id, json_str) tuples for the cache."""
        session = _get_session()

        pxd_ids = self._get_all_pxd_ids(session)
        logger.info("Starting individual dataset fetches for %s datasets", len(pxd_ids))

        count = 0
        errors = 0
        for i, pxd_id in enumerate(pxd_ids):
            try:
                dataset = self._fetch_dataset(session, pxd_id)
                yield (pxd_id, json.dumps(dataset))
                count += 1
                if count % 500 == 0:
                    logger.info("Cached %s / %s records (errors: %s)", count, len(pxd_ids), errors)
            except requests.exceptions.RequestException as e:
                errors += 1
                logger.error("Error fetching %s: %s", pxd_id, e)
                continue
            except Exception as e:
                errors += 1
                logger.error("Error caching %s: %s", pxd_id, e)
                continue

        logger.info("Finished loading cache. Total cached: %s, Errors: %s", count, errors)

    def parse(self, records):
        """Parse cached records into NDE-schema dataset documents."""
        count = 0
        errors = 0
        for record in records:
            pxd_id = record[0]
            try:
                dataset = json.loads(record[1])
                result = _parse_dataset(dataset)
                if result:
                    yield result
                    count += 1
                    if count % 500 == 0:
                        logger.info("Parsed %s records (errors: %s)", count, errors)
            except Exception as e:
                errors += 1
                logger.error("Error parsing %s: %s", pxd_id, e)
                continue

        logger.info("Finished parsing. Total records: %s, Errors: %s", count, errors)
