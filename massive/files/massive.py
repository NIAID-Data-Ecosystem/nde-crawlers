import datetime as dt
import hashlib
import json
import logging
import math
import os
import re
import time
from datetime import datetime

from bs4 import BeautifulSoup, SoupStrainer
import requests
from requests.adapters import HTTPAdapter
from sql_database import NDEDatabase
from urllib3.util.retry import Retry

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

BASE_URL = "https://massive.ucsd.edu/ProteoSAFe"
QUERY_DATASETS_URL = f"{BASE_URL}/QueryDatasets"
MASSIVE_CATALOG = {
    "name": "Mass Spectrometry Interactive Virtual Environment (MassIVE)",
    "url": "https://massive.ucsd.edu/ProteoSAFe/static/massive.jsp",
    "@type": "DataCatalog",
}

PAGE_SIZE = int(os.getenv("MASSIVE_PAGE_SIZE", "1000"))
REQUEST_TIMEOUT = int(os.getenv("MASSIVE_REQUEST_TIMEOUT", "120"))
MIN_EXPECTED_RECORDS = int(os.getenv("MASSIVE_MIN_EXPECTED_RECORDS", "1000"))
MIN_COMPLETION_RATIO = float(os.getenv("MASSIVE_MIN_COMPLETION_RATIO", "0.95"))
FETCH_HTML_DETAILS = os.getenv("MASSIVE_FETCH_HTML_DETAILS", "true").casefold() in {"1", "true", "yes", "y"}
HTML_DETAILS_CACHE_PATH = os.getenv("MASSIVE_HTML_DETAILS_CACHE", "/cache/massive_html_details.json")
HTML_DETAIL_SLEEP = float(os.getenv("MASSIVE_HTML_DETAIL_SLEEP", "1.0"))
HTML_CACHE_SAVE_INTERVAL = int(os.getenv("MASSIVE_HTML_CACHE_SAVE_INTERVAL", "100"))
USE_SQL_CACHE = os.getenv("MASSIVE_USE_SQL_CACHE", "true").casefold() in {"1", "true", "yes", "y"}
SQL_CACHE_EXPIRE_DAYS = int(os.getenv("MASSIVE_SQL_CACHE_EXPIRE_DAYS", "30"))
UPDATE_KNOWN_PAGE_LIMIT = int(os.getenv("MASSIVE_UPDATE_KNOWN_PAGE_LIMIT", "1"))
# The dataset history behind the dataset page's "Dataset History", for release and update dates.
FETCH_HISTORY = os.getenv("MASSIVE_FETCH_HISTORY", "true").casefold() in {"1", "true", "yes", "y"}
HISTORY_URL = f"{BASE_URL}/MassiveServlet"
HISTORY_CACHE_PATH = os.getenv("MASSIVE_HISTORY_CACHE", "/cache/massive_history.json")
# MassIVE answers 429 to bursts, so history requests are paced.
HISTORY_SLEEP = float(os.getenv("MASSIVE_HISTORY_SLEEP", "1.0"))
HISTORY_HEADERS = {"Accept": "application/json", "User-Agent": "NDE-MassIVE-crawler/1.0"}
# Listing fields that change when a dataset is updated: a dataset's cached history is read
# again only when one of them changes.
HISTORY_SIGNATURE_FIELDS = (
    "file_count",
    "fileSizeKB",
    "reanalyses",
    "quant_reanalyses",
    "title",
    "description",
    "keywords",
    "publication_list",
    "privacy",
)
# The history event that made a dataset public.
PUBLIC_EVENT = "MAKE-DATASET-PUBLIC"
# MassIVE's FTP server; massive.ucsd.edu no longer answers FTP.
FTP_HOST = "massive-ftp.ucsd.edu"

DATE = re.compile(r"\d{4}-\d{2}-\d{2}")
DOI = re.compile(r"10\.\d{4,9}/[^\s\"<>]+")
PMID = re.compile(r"(?:PMID:?\s*)?(\d+)", re.IGNORECASE)
PMCID = re.compile(r"PMC\d+")
MS_ACCESSION = re.compile(r"MS:(\d{7})")
TAXON = re.compile(r"(.*?)\s*\(NCBITaxon:(\d+)\)")
CONTAINER = re.compile(r"RMSV\d+")
# Repository paths name their FTP volume ("/data/massive-v15"). The paths without
# one ("/data/massive", "/rzpool_repo/MassIVE") are served from v08.
FTP_VOLUME = re.compile(r"-([a-z]\d+)/?$")
DEFAULT_FTP_VOLUME = "v08"
# Values MassIVE uses for "not given".
PLACEHOLDERS = {"", "null", "n/a", "na", "none", "unknown"}
# PSI-MS "instrument model", the parent term, given when no model was picked.
GENERIC_INSTRUMENT = "MS:1000031"
# MassIVE's "DatasetType:" keyword values as EDAM topics.
DATASET_TYPE_TOPICS = {
    "proteomics": ("Proteomics", "topic_0121"),
    "metabolomics": ("Metabolomics", "topic_3172"),
    "lipidomics": ("Lipidomics", "topic_0153"),
}

# Set when MassIVE still answers 429 after the session's retries: the rest of the
# run skips dataset-page lookups instead of waiting out the rate limit on each one.
_html_details_paused = False
_history_paused = False
# The dates last read from each dataset's history; they stand in when the history can't be read.
_history_cache = None
_history_unsaved = 0


def make_session():
    retry = Retry(
        total=6,
        connect=6,
        read=6,
        status=6,
        backoff_factor=2,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET"]),
        respect_retry_after_header=True,
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=4, pool_maxsize=4)
    session = requests.Session()
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update(
        {
            "Accept": "application/json, text/plain, */*",
            "User-Agent": "NDE-MassIVE-crawler/1.0",
        }
    )
    return session


def _request_json(session, url, params):
    response = session.get(url, params=params, timeout=REQUEST_TIMEOUT)
    response.raise_for_status()
    return response.json()


def _get_query_value():
    # The leading # is part of the MassIVE UI query format. requests will URL-encode it once.
    return '#{"query":{},"table_sort_history":"createdMillis_dsc"}'


def fetch_dataset_pages(session=None, page_size=PAGE_SIZE):
    close_session = session is None
    session = session or make_session()
    query_params = {
        "pageSize": page_size,
        "offset": 0,
        "query": _get_query_value(),
    }
    page = 1
    total_rows = None

    try:
        while True:
            data = _request_json(session, QUERY_DATASETS_URL, query_params)
            row_data = data.get("row_data", [])
            if total_rows is None and data.get("total_rows") is not None:
                try:
                    total_rows = int(data["total_rows"])
                except (TypeError, ValueError):
                    logger.warning("Unexpected MassIVE total_rows value: %s", data["total_rows"])

            logger.info(
                "Processed MassIVE page %s: offset=%s rows=%s total_rows=%s",
                page,
                query_params["offset"],
                len(row_data),
                total_rows,
            )
            if not row_data:
                break

            yield row_data, total_rows

            query_params["offset"] += len(row_data)
            page += 1
            if total_rows is not None and query_params["offset"] >= total_rows:
                break
    finally:
        if close_session:
            session.close()


def fetch_dataset_ids():
    dataset_ids = []
    with make_session() as session:
        for row_data, _total_rows in fetch_dataset_pages(session=session):
            for item in row_data:
                if dataset_id := item.get("dataset"):
                    dataset_ids.append(dataset_id)

    return dataset_ids


def fetch_dataset(dataset_id, session=None):
    close_session = session is None
    session = session or make_session()
    params = {
        "pageSize": 30,
        "offset": 0,
        "query": json.dumps({"title_input": dataset_id}, separators=(",", ":")),
    }
    try:
        return _request_json(session, QUERY_DATASETS_URL, params=params)
    finally:
        if close_session:
            session.close()


def fetch_html_content(task, session=None):
    close_session = session is None
    url = f"https://massive.ucsd.edu/ProteoSAFe/dataset.jsp?task={task}"
    session = session or make_session()
    try:
        response = session.get(url, timeout=REQUEST_TIMEOUT)
        response.raise_for_status()
        return response.text
    finally:
        if close_session:
            session.close()


def parse_html_for_doi_and_license(html_content):
    soup = BeautifulSoup(html_content, "html.parser", parse_only=SoupStrainer("p"))
    p_tag = soup.find("p")

    doi = None
    license_url = None

    if p_tag:
        doi_link = p_tag.find("a", href=lambda href: href and "doi.org" in href)
        if doi_link:
            doi = doi_link.text.strip().replace("doi:", "")

        license_link = p_tag.find("a", href=lambda href: href and "creativecommons.org" in href)
        if license_link:
            license_url = license_link["href"].strip()

    return doi, license_url


def load_html_details_cache(cache_path=HTML_DETAILS_CACHE_PATH):
    if not cache_path or not os.path.exists(cache_path):
        return {}

    try:
        with open(cache_path, "r") as cache_file:
            cache = json.load(cache_file)
    except Exception as e:
        logger.warning("Could not load MassIVE HTML details cache %s: %s", cache_path, e)
        return {}

    if not isinstance(cache, dict):
        logger.warning("Ignoring unexpected MassIVE HTML details cache format in %s", cache_path)
        return {}
    return cache


def save_html_details_cache(cache, cache_path=HTML_DETAILS_CACHE_PATH):
    if not cache_path:
        return

    try:
        cache_dir = os.path.dirname(cache_path)
        if cache_dir:
            os.makedirs(cache_dir, exist_ok=True)
        tmp_path = f"{cache_path}.{os.getpid()}.tmp"
        with open(tmp_path, "w") as cache_file:
            json.dump(cache, cache_file, sort_keys=True)
        os.replace(tmp_path, cache_path)
    except Exception as e:
        logger.warning("Could not save MassIVE HTML details cache %s: %s", cache_path, e)


def get_html_details(task, session=None, cache=None):
    """DOI and license from a dataset's page, or (None, None) when the page can't be fetched.

    A failed lookup isn't cached, so a later run retries it instead of the whole
    crawl failing on one page.
    """
    global _html_details_paused
    if cache is not None and task in cache:
        detail = cache[task] or {}
        return detail.get("doi"), detail.get("license")
    if _html_details_paused:
        return None, None

    try:
        html_content = fetch_html_content(task, session=session)
    except requests.exceptions.RequestException as e:
        if getattr(e.response, "status_code", None) == 429:
            _html_details_paused = True
            logger.warning("MassIVE is rate limiting dataset pages, skipping the rest for this run: %s", e)
        else:
            logger.warning("Could not fetch the MassIVE dataset page for task %s: %s", task, e)
        return None, None
    doi, license_url = parse_html_for_doi_and_license(html_content)
    if cache is not None:
        cache[task] = {"doi": doi, "license": license_url}
    if HTML_DETAIL_SLEEP > 0:
        time.sleep(HTML_DETAIL_SLEEP)
    return doi, license_url


def _history_dates(events):
    """The date a dataset was made public and, when something happened to it on a later day, the latest such day."""
    stamps = sorted(
        (str(event.get("date")), str(event.get("workflow") or ""))
        for event in events or []
        if isinstance(event, dict) and DATE.match(str(event.get("date") or ""))
    )
    if not (published := next((stamp[:10] for stamp, workflow in stamps if workflow == PUBLIC_EVENT), None)):
        return {}
    dates = {"date_published": published}
    if (latest := stamps[-1][0][:10]) > published:
        dates["date_modified"] = latest
    return dates


def _history_signature(item):
    """A digest of the listing fields that change when a dataset is updated."""
    values = json.dumps([item.get(field) for field in HISTORY_SIGNATURE_FIELDS], sort_keys=True, default=str)
    return hashlib.sha1(values.encode("utf-8")).hexdigest()


def get_history_dates(item):
    """The release and latest update dates of a listed dataset, from MassIVE's dataset history.

    The dates are cached with the listing fields they were read under, and read again only
    when those change: the release date never does, and an update changes the files,
    reanalyses or description. When the history can't be read, the cached dates stand.
    """
    global _history_paused, _history_cache, _history_unsaved
    if _history_cache is None:
        _history_cache = load_html_details_cache(HISTORY_CACHE_PATH)
    dataset_id, signature = item["dataset"], _history_signature(item)
    cached = _history_cache.get(dataset_id) or {}
    dates = {key: value for key, value in cached.items() if key != "signature"}
    if cached.get("signature") == signature or _history_paused:
        return dates
    try:
        # No retries: on 429 the session's would wait minutes per dataset.
        response = requests.get(
            HISTORY_URL,
            params={"function": "massivehistory", "massiveid": dataset_id},
            headers=HISTORY_HEADERS,
            timeout=30,
        )
        response.raise_for_status()
        dates = _history_dates(response.json())
    except (requests.exceptions.RequestException, ValueError) as e:
        if getattr(getattr(e, "response", None), "status_code", None) == 429:
            _history_paused = True
            logger.warning("MassIVE is rate limiting dataset histories, using cached dates for the rest: %s", e)
        else:
            logger.warning("Could not read the MassIVE dataset history of %s: %s", dataset_id, e)
        return dates
    _history_cache[dataset_id] = {**dates, "signature": signature}
    _history_unsaved += 1
    if _history_unsaved >= HTML_CACHE_SAVE_INTERVAL:
        save_history_cache()
    if HISTORY_SLEEP > 0:
        time.sleep(HISTORY_SLEEP)
    return dates


def save_history_cache():
    global _history_unsaved
    if _history_cache is not None and _history_unsaved:
        save_html_details_cache(_history_cache, HISTORY_CACHE_PATH)
        _history_unsaved = 0


def _split_identifier_values(value):
    if not value or str(value).casefold() == "null":
        return []

    for separator in ("###", ";", ","):
        value = str(value).replace(separator, " ")
    return [part.strip() for part in value.split() if part.strip()]


def _unique_identifiers(identifiers):
    unique = []
    seen = set()
    for identifier in identifiers:
        key = identifier.casefold()
        if key in seen:
            continue
        seen.add(key)
        unique.append(identifier)
    return unique


def _get_px_accessions(item):
    accessions = _split_identifier_values(item.get("px"))
    for annotation in item.get("annotations") or []:
        if annotation.get("name") == "px_accession":
            accessions.extend(_split_identifier_values(annotation.get("value")))
    return _unique_identifiers(accessions)


def _repair_text(value):
    """Undo text MassIVE stores as UTF-8 but serves as ISO-8859-1 ("naÃ¯ve" → "naïve").

    A string changes only when its Latin-1 bytes are valid UTF-8, so text that
    really is Latin-1 ("Rellán") is left alone.
    """
    if isinstance(value, str):
        try:
            return value.encode("latin-1").decode("utf-8")
        except (UnicodeEncodeError, UnicodeDecodeError):
            return value
    if isinstance(value, list):
        return [_repair_text(v) for v in value]
    if isinstance(value, dict):
        return {key: _repair_text(v) for key, v in value.items()}
    return value


def _text(value):
    """`value` stripped, or None when it is empty or a placeholder."""
    value = str(value or "").strip()
    return value if value.casefold() not in PLACEHOLDERS else None


def _unique(values, key=str.casefold):
    """`values` without repeats, in their first-seen order."""
    seen = {}
    for value in values:
        seen.setdefault(key(value), value)
    return list(seen.values())


def _content_size(size_kb):
    """A dataset size in kilobytes as MassIVE shows it, e.g. "7.05 GB"."""
    try:
        size = float(size_kb)
    except (TypeError, ValueError):
        return None
    if not (math.isfinite(size) and size > 0):
        return None
    for unit in ("KB", "MB", "GB", "TB"):
        if size < 1024:
            return f"{size:.2f} {unit}"
        size /= 1024
    return f"{size:.2f} PB"


def _date_created(item):
    """create_time ("2026-11-23 02:44:57", or with ".0" before 2026-11), or createdMillis."""
    if DATE.match(create_time := str(item.get("create_time") or "").strip()):
        return create_time[:10]
    try:
        return datetime.fromtimestamp(int(item["createdMillis"]) / 1000, tz=dt.timezone.utc).strftime("%Y-%m-%d")
    except (KeyError, TypeError, ValueError, OverflowError, OSError):
        return None


def map_instruments(item):
    """The instruments as terms, with the PSI-MS accession MassIVE gives for a picked model.

    `instrument` holds the accessions (or free text), ";"-separated, in the
    order of the names in `instrument_resolved`.
    """
    names = [name.strip() for name in str(item.get("instrument_resolved") or "").split("###") if name.strip()]
    accessions = [part.strip() for part in str(item.get("instrument") or "").split(";") if part.strip()]
    if len(accessions) != len(names):
        accessions = [None] * len(names)
    terms = []
    for name, accession in zip(names, accessions):
        if name.casefold() in PLACEHOLDERS or GENERIC_INSTRUMENT in (name, accession):
            continue
        term = {"@type": "DefinedTerm", "name": name}
        if accession and (match := MS_ACCESSION.fullmatch(accession)):
            term["identifier"] = match.group(1)
            term["url"] = f"http://purl.obolibrary.org/obo/MS_{match.group(1)}"
            term["inDefinedTermSet"] = "MS"
        terms.append(term)
    return _unique(terms, key=lambda term: term["name"].casefold())


def map_species(item):
    """The species, with the NCBI Taxonomy id in "Homo sapiens (NCBITaxon:9606)".

    The hub's terms stage still standardizes them: it skips only terms that
    already have an inDefinedTermSet.
    """
    terms = []
    for value in str(item.get("species_resolved") or "").split("###"):
        if not (value := _text(value)):
            continue
        term = {"@type": "DefinedTerm", "name": value}
        if match := TAXON.fullmatch(value):
            term["name"], term["identifier"] = match.group(1).strip(), match.group(2)
        if term["name"]:
            terms.append(term)
    return terms


def map_keywords(keywords):
    """The keywords, and the DatasetType keyword as topicCategory terms.

    "DatasetType:Other (HDX-MS)" stays a keyword, as "HDX-MS", unless it names
    a type with an EDAM topic.
    """
    if not (keywords := _text(keywords)):
        return [], []
    kept, topics = [], []
    for keyword in keywords.split("###") if "###" in keywords else keywords.split(", "):
        if not (keyword := keyword.strip()):
            continue
        if keyword.casefold().startswith("datasettype:"):
            keyword = keyword.split(":", 1)[1].strip()
            if other := re.fullmatch(r"Other\s*\((.*)\)", keyword, re.IGNORECASE):
                keyword = other.group(1).strip()
            if topic := DATASET_TYPE_TOPICS.get(keyword.casefold()):
                name, topic_id = topic
                topics.append(
                    {
                        "@type": "DefinedTerm",
                        "name": name,
                        "identifier": topic_id,
                        "url": f"http://edamontology.org/{topic_id}",
                        "inDefinedTermSet": "EDAM",
                    }
                )
                continue
            if keyword.casefold() in ("", "other"):
                continue
        kept.append(keyword)
    return _unique(kept), _unique(topics, key=lambda term: term["identifier"])


def map_publications(publications):
    """MassIVE's publications as (PMIDs, PMCIDs, citations of the others).

    The hub's citations stage builds each PMID's or PMCID's citation from PubMed.
    A citation of our own for the same paper would sit next to it as a duplicate,
    so only the other publications get one. Their `citation` is the journal
    reference ("Nat Metab. 2025 Sep;7(9):1791-1800."); a DOI written into it
    becomes the `doi`, which the hub also looks up in PubMed.
    """
    pmids, pmcs, citations = [], [], []
    for publication in publications or []:
        if not isinstance(publication, dict):
            continue
        match = PMID.fullmatch(str(publication.get("pmid") or "").strip())
        if match and (pmid := match.group(1).lstrip("0")):
            pmids.append(pmid)
            continue
        if PMCID.fullmatch(pmcid := str(publication.get("pmcid") or "").strip().upper()):
            pmcs.append(pmcid)
            continue
        citation = {"@type": "ScholarlyArticle"}
        if title := _text(publication.get("title")):
            citation["name"] = title
        # One string, in whichever style the submitter wrote it.
        if authors := _text(publication.get("authors")):
            citation["author"] = {"@type": "Person", "name": authors}
        if reference := _text(publication.get("citation")):
            citation["citation"] = reference
            if doi := DOI.search(reference):
                citation["doi"] = doi.group(0).rstrip(".,;:)]}'")
        if abstract := _text(publication.get("abstract")):
            citation["abstract"] = abstract
        if "name" in citation or "citation" in citation:
            citations.append(citation)

    # A paper can be listed twice, once without its reference: merge by title.
    merged = {}
    for citation in citations:
        key = (citation.get("name") or citation["citation"]).casefold()
        for field, value in citation.items():
            merged.setdefault(key, {}).setdefault(field, value)
    return _unique(pmids), _unique(pmcs), list(merged.values())


def parse_dataset_row(
    item, session=None, fetch_html_details=FETCH_HTML_DETAILS, html_details_cache=None, fetch_history=False
):
    identifier = item.get("dataset")
    if not identifier:
        return None
    item = _repair_text(item)
    if fetch_history:
        item = {**item, **get_history_dates(item)}

    catalog = {**MASSIVE_CATALOG, "versionDate": datetime.today().strftime("%Y-%m-%d")}
    output = {
        "includedInDataCatalog": catalog,
        "@type": "Dataset",
        "identifier": identifier,
        "_id": identifier.lower(),
    }

    if px_accessions := _get_px_accessions(item):
        output["identifier"] = _unique_identifiers([identifier] + px_accessions)

    doi = item.get("doi")
    license_url = item.get("license")
    if doi:
        output["doi"] = doi
    if license_url:
        output["license"] = license_url

    if task := item.get("task"):
        output["url"] = f"{BASE_URL}/dataset.jsp?task={task}"
        output["includedInDataCatalog"]["archivedAt"] = output["url"]

        if fetch_html_details and (not doi or not license_url):
            html_doi, html_license_url = get_html_details(task, session=session, cache=html_details_cache)
            if not doi and html_doi:
                output["doi"] = html_doi
            if not license_url and html_license_url:
                output["license"] = html_license_url

    if repo_path := str(item.get("repo_path") or "").strip():
        volume = match.group(1) if (match := FTP_VOLUME.search(repo_path)) else DEFAULT_FTP_VOLUME
        output["distribution"] = {
            "@type": "DataDownload",
            "contentUrl": f"ftp://{FTP_HOST}/{volume}/{identifier}/",
        }
        if content_size := _content_size(item.get("fileSizeKB")):
            output["distribution"]["contentSize"] = content_size

    if title := item.get("title"):
        output["name"] = title

    # "site" names the ProteoSAFe server (massive.ucsd.edu), not a publisher, so it isn't mapped.

    if description := item.get("description"):
        if description != "null":
            output["description"] = description

    keywords, topics = map_keywords(item.get("keywords"))
    if keywords:
        output["keywords"] = keywords
    if topics:
        output["topicCategory"] = topics

    if date_created := _date_created(item):
        output["dateCreated"] = date_created
    else:
        logger.warning("Could not parse create_time for %s: %s", identifier, item.get("create_time"))
    # The release (MAKE-DATASET-PUBLIC) and latest later event in the dataset's history.
    if date_published := item.get("date_published"):
        output["datePublished"] = date_published
    if date_modified := item.get("date_modified"):
        output["dateModified"] = date_modified

    if measurement_techniques := map_instruments(item):
        output["measurementTechnique"] = measurement_techniques

    if species := map_species(item):
        output["species"] = species

    if author_name := item.get("pis"):
        pis_list = []
        for pi in author_name:
            if not (name := _text(pi.get("name"))):
                continue
            pi_data = {"@type": "Person", "name": name}
            if institution := _text(pi.get("institution")):
                pi_data["affiliation"] = {"@type": "Organization", "name": institution}
            pis_list.append(pi_data)
        if pis_list:
            output["author"] = pis_list

    pmids, pmcs, citations = map_publications(item.get("publications"))
    if pmids:
        output["pmids"] = ",".join(pmids)
    if pmcs:
        output["pmcs"] = ",".join(pmcs)
    if citations:
        output["citation"] = citations

    # Reanalysis containers (RMSV) collect reanalyses of this dataset.
    containers = [c.get("container") for c in item.get("containers") or [] if isinstance(c, dict)]
    containers += str(item.get("container_list") or "").split("|-***-|")
    if containers := _unique(c.strip() for c in containers if CONTAINER.fullmatch(str(c or "").strip())):
        output["isBasisFor"] = [
            {"@type": "CreativeWork", "identifier": container, "url": f"{BASE_URL}/QueryMSV?id={container}"}
            for container in containers
        ]

    if privacy := item.get("privacy"):
        if privacy == "Public":
            output["conditionsOfAccess"] = "Open"
        else:
            output["conditionsOfAccess"] = "Closed"

    default_measurement_technique = {
        "@type": "DefinedTerm",
        "name": "Mass Spectrometry",
        "url": "https://ontobee.org/ontology/MMO?iri=http://purl.obolibrary.org/obo/MMO_0000534",
        "identifier": "MMO_0000534",
    }
    output.setdefault("measurementTechnique", [])
    output["measurementTechnique"].append(default_measurement_technique)

    return output


def parse_dataset(json_data, session=None, fetch_html_details=FETCH_HTML_DETAILS, html_details_cache=None):
    row_data = json_data.get("row_data", [])
    if not row_data:
        return {}
    return parse_dataset_row(
        row_data[0],
        session=session,
        fetch_html_details=fetch_html_details,
        html_details_cache=html_details_cache,
    )


def _expected_floor(total_rows, min_expected_records=MIN_EXPECTED_RECORDS, min_completion_ratio=MIN_COMPLETION_RATIO):
    expected_floor = min_expected_records
    if total_rows is not None:
        expected_floor = max(expected_floor, math.ceil(total_rows * min_completion_ratio))
    return expected_floor


def _validate_record_count(count, total_rows=None, skipped=0, expected_floor=None):
    expected_floor = expected_floor or _expected_floor(total_rows)
    if count < expected_floor:
        raise RuntimeError(
            f"MassIVE crawl produced {count} records, below expected floor {expected_floor} "
            f"(total_rows={total_rows}, skipped={skipped}). Refusing to publish a partial dump."
        )


class MassIVEDatabase(NDEDatabase):
    SQL_DB = "massive.db"
    EXPIRE = dt.timedelta(days=SQL_CACHE_EXPIRE_DAYS)

    def __init__(
        self,
        fetch_html_details=FETCH_HTML_DETAILS,
        min_expected_records=MIN_EXPECTED_RECORDS,
        min_completion_ratio=MIN_COMPLETION_RATIO,
    ):
        super().__init__()
        self.fetch_html_details = fetch_html_details
        self.min_expected_records = min_expected_records
        self.min_completion_ratio = min_completion_ratio
        self.loaded_total_rows = None
        self.loaded_expected_floor = None
        self.update_cache_checked = False
        self.updated_record_count = 0

    def _cached_ids(self):
        import sqlite3

        with sqlite3.connect(self.db_path) as con:
            c = con.cursor()
            c.execute("""SELECT name FROM sqlite_master WHERE type='table' AND name='cache' COLLATE NOCASE""")
            if not c.fetchone():
                return set()
            c.execute("SELECT _id FROM cache")
            return {row[0] for row in c}

    def _cache_record_for_item(self, item, session, html_details_cache=None):
        identifier = item.get("dataset")
        if not identifier:
            return None

        enriched_item = dict(item)
        task = enriched_item.get("task")
        if self.fetch_html_details and task and (not enriched_item.get("doi") or not enriched_item.get("license")):
            doi, license_url = get_html_details(task, session=session, cache=html_details_cache)
            if doi and not enriched_item.get("doi"):
                enriched_item["doi"] = doi
            if license_url and not enriched_item.get("license"):
                enriched_item["license"] = license_url

        return identifier.lower(), json.dumps(enriched_item, separators=(",", ":"))

    def _save_html_details_cache_if_needed(self, html_details_cache, saved_cache_size):
        if html_details_cache is None:
            return saved_cache_size
        if len(html_details_cache) - saved_cache_size >= HTML_CACHE_SAVE_INTERVAL:
            save_html_details_cache(html_details_cache)
            return len(html_details_cache)
        return saved_cache_size

    def load_cache(self):
        count = 0
        skipped = 0
        total_rows = None
        seen_ids = set()
        html_details_cache = load_html_details_cache() if self.fetch_html_details else None
        saved_cache_size = len(html_details_cache) if html_details_cache is not None else 0

        try:
            with make_session() as session:
                for row_data, page_total_rows in fetch_dataset_pages(session=session):
                    if page_total_rows is not None:
                        total_rows = page_total_rows
                    for item in row_data:
                        identifier = item.get("dataset")
                        if not identifier:
                            skipped += 1
                            continue

                        cache_id = identifier.lower()
                        if cache_id in seen_ids:
                            logger.warning("Skipping duplicate MassIVE id %s", cache_id)
                            skipped += 1
                            continue
                        seen_ids.add(cache_id)

                        record = self._cache_record_for_item(item, session, html_details_cache=html_details_cache)
                        if not record:
                            skipped += 1
                            continue

                        count += 1
                        if count % 1000 == 0:
                            logger.info("Cached %s MassIVE datasets", count)

                        saved_cache_size = self._save_html_details_cache_if_needed(
                            html_details_cache,
                            saved_cache_size,
                        )

                        yield record
        finally:
            if html_details_cache is not None and len(html_details_cache) != saved_cache_size:
                save_html_details_cache(html_details_cache)

        expected_floor = _expected_floor(
            total_rows,
            min_expected_records=self.min_expected_records,
            min_completion_ratio=self.min_completion_ratio,
        )
        _validate_record_count(count, total_rows=total_rows, skipped=skipped, expected_floor=expected_floor)
        self.loaded_total_rows = total_rows or count
        self.loaded_expected_floor = expected_floor
        logger.info("Finished loading MassIVE cache: cached=%s skipped=%s total_rows=%s", count, skipped, total_rows)

    def mark_cache_complete(self):
        if self.loaded_total_rows is not None:
            self._upsert_metadata("total_rows", str(self.loaded_total_rows))
        if self.loaded_expected_floor is not None:
            self._upsert_metadata("expected_floor", str(self.loaded_expected_floor))
        super().mark_cache_complete()

    def update_cache(self):
        if UPDATE_KNOWN_PAGE_LIMIT <= 0:
            logger.info(
                "MassIVE SQL cache updates disabled by MASSIVE_UPDATE_KNOWN_PAGE_LIMIT=%s",
                UPDATE_KNOWN_PAGE_LIMIT,
            )
            return None

        cached_ids = self._cached_ids()
        if not cached_ids:
            yield from self.load_cache()
            return

        count = 0
        skipped = 0
        html_details_cache = load_html_details_cache() if self.fetch_html_details else None
        saved_cache_size = len(html_details_cache) if html_details_cache is not None else 0

        try:
            with make_session() as session:
                for page_number, (row_data, _page_total_rows) in enumerate(
                    fetch_dataset_pages(session=session),
                    start=1,
                ):
                    if page_number > UPDATE_KNOWN_PAGE_LIMIT:
                        break

                    for item in row_data:
                        identifier = item.get("dataset")
                        if not identifier:
                            skipped += 1
                            continue
                        cache_id = identifier.lower()
                        if cache_id in cached_ids:
                            continue

                        record = self._cache_record_for_item(item, session, html_details_cache=html_details_cache)
                        if not record:
                            skipped += 1
                            continue

                        cached_ids.add(cache_id)
                        count += 1
                        yield record

                        saved_cache_size = self._save_html_details_cache_if_needed(
                            html_details_cache,
                            saved_cache_size,
                        )
        finally:
            if html_details_cache is not None and len(html_details_cache) != saved_cache_size:
                save_html_details_cache(html_details_cache)

        self.update_cache_checked = True
        self.updated_record_count = count
        logger.info("Finished updating MassIVE cache: new=%s skipped=%s", count, skipped)

    def parse(self, records):
        count = 0
        skipped = 0
        expected_floor = int(self.metadata_value("expected_floor") or MIN_EXPECTED_RECORDS)
        total_rows = self.metadata_value("total_rows")
        total_rows = int(total_rows) if total_rows else None

        with make_session() as session:
            try:
                for record_id, data in records:
                    try:
                        item = json.loads(data)
                        parsed_dataset = parse_dataset_row(
                            item,
                            session=session,
                            fetch_html_details=False,
                            fetch_history=FETCH_HISTORY,
                        )
                    except Exception as e:
                        logger.warning("Could not parse cached MassIVE record %s: %s", record_id, e)
                        skipped += 1
                        continue

                    if not parsed_dataset:
                        skipped += 1
                        continue

                    count += 1
                    if count % 1000 == 0:
                        logger.info("Parsed %s cached MassIVE datasets", count)
                    yield parsed_dataset
            finally:
                save_history_cache()

        _validate_record_count(count, total_rows=total_rows, skipped=skipped, expected_floor=expected_floor)
        logger.info("Finished MassIVE SQL cache parse: parsed=%s skipped=%s total_rows=%s", count, skipped, total_rows)

    def upload(self):
        if self.is_cache_expired() or self.NO_CACHE:
            self.new_cache()
            self.dump(self.load_cache())
            self.mark_cache_complete()
        else:
            logger.info("Checking MassIVE SQL cache for new records.")
            self.dump(self.update_cache())
            if self.loaded_total_rows is not None:
                self.mark_cache_complete()
            elif self.update_cache_checked:
                self.insert_last_updated()
                if self.updated_record_count:
                    logger.info("Updated MassIVE SQL cache with %s new records.", self.updated_record_count)
                else:
                    logger.info("No new MassIVE records found for SQL cache update.")

        return self.parse(self.retreive_cache())


def parse_live(
    fetch_html_details=FETCH_HTML_DETAILS,
    min_expected_records=MIN_EXPECTED_RECORDS,
    min_completion_ratio=MIN_COMPLETION_RATIO,
):
    count = 0
    skipped = 0
    total_rows = None
    seen_ids = set()
    html_details_cache = load_html_details_cache() if fetch_html_details else None
    saved_cache_size = len(html_details_cache) if html_details_cache is not None else 0

    try:
        with make_session() as session:
            for row_data, page_total_rows in fetch_dataset_pages(session=session):
                if page_total_rows is not None:
                    total_rows = page_total_rows
                for item in row_data:
                    parsed_dataset = parse_dataset_row(
                        item,
                        session=session,
                        fetch_html_details=fetch_html_details,
                        html_details_cache=html_details_cache,
                        fetch_history=FETCH_HISTORY,
                    )
                    if not parsed_dataset:
                        skipped += 1
                        continue

                    doc_id = parsed_dataset["_id"]
                    if doc_id in seen_ids:
                        logger.warning("Skipping duplicate MassIVE id %s", doc_id)
                        skipped += 1
                        continue

                    seen_ids.add(doc_id)
                    count += 1
                    if count % 1000 == 0:
                        logger.info("Parsed %s MassIVE datasets", count)

                    if (
                        html_details_cache is not None
                        and len(html_details_cache) - saved_cache_size >= HTML_CACHE_SAVE_INTERVAL
                    ):
                        save_html_details_cache(html_details_cache)
                        saved_cache_size = len(html_details_cache)

                    yield parsed_dataset
    finally:
        if html_details_cache is not None and len(html_details_cache) != saved_cache_size:
            save_html_details_cache(html_details_cache)
        save_history_cache()

    expected_floor = _expected_floor(
        total_rows,
        min_expected_records=min_expected_records,
        min_completion_ratio=min_completion_ratio,
    )
    _validate_record_count(count, total_rows=total_rows, skipped=skipped, expected_floor=expected_floor)

    logger.info("Finished MassIVE crawl: parsed=%s skipped=%s total_rows=%s", count, skipped, total_rows)


def parse(
    fetch_html_details=FETCH_HTML_DETAILS,
    min_expected_records=MIN_EXPECTED_RECORDS,
    min_completion_ratio=MIN_COMPLETION_RATIO,
):
    if USE_SQL_CACHE:
        database = MassIVEDatabase(
            fetch_html_details=fetch_html_details,
            min_expected_records=min_expected_records,
            min_completion_ratio=min_completion_ratio,
        )
        yield from database.upload()
    else:
        yield from parse_live(
            fetch_html_details=fetch_html_details,
            min_expected_records=min_expected_records,
            min_completion_ratio=min_completion_ratio,
        )
