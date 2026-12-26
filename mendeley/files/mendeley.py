import logging
import re
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import dateutil.parser as parser
import requests
from requests.adapters import HTTPAdapter
from requests.packages.urllib3.util.retry import Retry
from sickle import Sickle
from sickle.oaiexceptions import OAIError

# A Crossref Funder ID as a DOI URL; sent as the bare number, Crossref's own form.
CROSSREF_FUNDER_URL = re.compile(r"^https?://(dx\.)?doi\.org/10\.13039/", re.IGNORECASE)

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

url_count = 0

# Function that returns a response using requests, used in ThreadPoolExecutor later on

session = requests.Session()
retries = Retry(total=5, backoff_factor=0.1, status_forcelist=[500, 502, 503, 504])
adapter = HTTPAdapter(max_retries=retries)
session.mount("http://", adapter)
session.mount("https://", adapter)

url_count = 0


def get_url(url):
    try:
        response = session.get(url, timeout=60)
        response.raise_for_status()
        return response
    except requests.exceptions.RequestException as e:
        logger.error(f"Error retrieving URL {url}: {e}")
        return None


# /public-api/datasets/<id> sometimes answers 200 with JSON that has no "id" (1,253 of 164,118 datasets
# on 2026-12-13); the same URL asked again gives the full record. Such answers are retried, then skipped.
METADATA_ATTEMPTS = 4
METADATA_RETRY_DELAY = 5  # seconds before the first retry, doubled after each
# The share of listed datasets that may give no record before the crawl fails, so that the hub keeps
# the last good file instead of uploading a thinned one (as in dash).
MAX_MISSING = 0.01


def get_metadata(url):
    """A dataset's metadata from the public API, or None if the request fails or no answer has an "id"."""
    global url_count
    url_count += 1
    if url_count % 1000 == 0:
        logger.info(f"Retrieved {url_count} Metadata Sources")
    for attempt in range(1, METADATA_ATTEMPTS + 1):
        if (response := get_url(url)) is None:
            return None
        try:
            metadata = response.json()
        except ValueError:
            metadata = None
        if isinstance(metadata, dict) and metadata.get("id"):
            return metadata
        if attempt < METADATA_ATTEMPTS:
            delay = METADATA_RETRY_DELAY * 2 ** (attempt - 1)
            logger.warning(
                f"No dataset id in the answer from {url}; retrying in {delay}s ({attempt}/{METADATA_ATTEMPTS})"
            )
            time.sleep(delay)
    logger.error(f"No dataset id in the answer from {url} after {METADATA_ATTEMPTS} attempts; skipping it")
    return None


# OAI-PMH pages that fail are retried with exponential backoff before the crawl gives up
OAI_MAX_ATTEMPTS = 5
OAI_RETRY_DELAY = 30  # seconds before the first retry, doubled after each failure


def with_oai_retries(call):
    # Sickle only moves to the next resumption token after a page parses cleanly, so calling
    # records.next again re-requests the page that failed. OAIError subclasses (badResumptionToken,
    # noRecordsMatch, ...) won't succeed on a retry; a bare OAIError is an error without a known code,
    # like the "Internal Server Error" Mendeley sometimes returns partway through the harvest.
    for attempt in range(1, OAI_MAX_ATTEMPTS + 1):
        try:
            return call()
        except (OAIError, requests.exceptions.RequestException) as e:
            protocol_error = isinstance(e, OAIError) and type(e) is not OAIError
            if protocol_error or attempt == OAI_MAX_ATTEMPTS:
                raise
            delay = OAI_RETRY_DELAY * 2 ** (attempt - 1)
            logger.warning(f"OAI-PMH request failed: {e!r}. Retrying in {delay}s ({attempt}/{OAI_MAX_ATTEMPTS})")
            time.sleep(delay)


def format_size(size):
    """A byte count as text with a 1000-based unit, e.g. 1754012023 -> "1.75 GB"."""
    if size < 1000:
        return f"{size} bytes"
    for unit in ("KB", "MB", "GB", "TB"):
        size /= 1000
        if size < 1000 or unit == "TB":
            return f"{size:.2f}".rstrip("0").rstrip(".") + f" {unit}"


def parse():
    sickle = Sickle("https://data.mendeley.com/oai", max_retries=3)
    records = with_oai_retries(lambda: sickle.ListRecords(metadataPrefix="oai_dc", ignore_deleted=True))

    logger.info("Retrieving Dataset ids")

    urls = []
    count = 0
    metadata_count = 0
    # Our first step is to grab all the individual dataset ids using the OAI-PMH and save them to a list
    while True:
        try:
            count += 1

            if count % 1000 == 0:
                logger.info(f"Retrieved {count} ids")

            record = with_oai_retries(records.next)
            metadata = record.metadata

            if relation := metadata.get("relation"):
                urls.append("https://data.mendeley.com/public-api/datasets/" + relation[0].split("/")[-1])

        except StopIteration:
            # Sickle also ends the list on a page with no records, no error and no token.
            if records.oai_response.xml.find(".//" + sickle.oai_namespace + "ListRecords") is None:
                raise RuntimeError(f"OAI-PMH page without ListRecords after {count - 1} records")
            logger.info("Finished Retrieving ids. Total ids: %s", count)
            # if StopIteration is raised, break from loop
            break

    logger.info("Retrieving Metadata Sources")

    # After we have the ids we use the function declared above and map the list of ids we've obtained from the OAI-PMH and ping their api for metadata.
    # Responses are parsed in order as they arrive.
    metadata_list = ThreadPoolExecutor(max_workers=3).map(get_metadata, urls)
    # TODO RESPONSE_LIST IS WHAT WE WANT TO CACHE

    missing = 0
    for metadata in metadata_list:
        if metadata is None:
            missing += 1
        else:
            metadata_count += 1
            if metadata_count % 1000 == 0:
                logger.info(f"Parsed {metadata_count} records")
            output = {
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "Mendeley Data",
                    "versionDate": datetime.today().isoformat(),
                    "url": "https://data.mendeley.com/",
                },
                "@type": "Dataset",
            }
            output["identifier"] = metadata["id"]
            output["_id"] = "Mendeley_" + metadata["id"]
            if doi := metadata.get("doi"):
                output["doi"] = doi["id"]
            if name := metadata.get("name"):
                output["name"] = name
            if description := metadata.get("description"):
                output["description"] = description
            if method := metadata.get("method"):
                output["isBasedOn"] = {"@type": "CreativeWork", "name": "Protocol", "description": method}
            credit_names = []
            if contributors := metadata.get("contributors"):
                authors = []
                for contributor in contributors:
                    author_obj = {"@type": "Person"}
                    if first_name := contributor.get("first_name"):
                        author_obj["givenName"] = first_name
                    if last_name := contributor.get("last_name"):
                        author_obj["familyName"] = last_name
                    if first_name and last_name:
                        author_obj["name"] = first_name + " " + last_name
                    credit_names.append(", ".join(part for part in (last_name, first_name) if part))
                    # orcid_id is a bare ORCID iD; ror_id is a full ROR URL.
                    if orcid_id := contributor.get("orcid_id"):
                        author_obj["identifier"] = "https://orcid.org/" + orcid_id
                    institution = contributor.get("institution") or {}
                    if institution_name := institution.get("name"):
                        author_obj["affiliation"] = {"@type": "Organization", "name": institution_name}
                        if ror_id := institution.get("ror_id"):
                            author_obj["affiliation"]["identifier"] = ror_id
                    authors.append(author_obj)
                output["author"] = authors
            if files := metadata.get("files"):
                output["distribution"] = []
                for file in files:
                    details = file.get("content_details") or {}
                    download = {
                        "@type": "DataDownload",
                        "name": file.get("filename"),
                        "encodingFormat": details.get("content_type"),
                        "contentUrl": details.get("download_url"),
                    }
                    if size := details.get("size"):
                        download["contentSize"] = format_size(size)
                    if created_date := details.get("created_date"):
                        download["dateModified"] = parser.parse(created_date).strftime("%Y-%m-%d")
                    output["distribution"].append({key: value for key, value in download.items() if value})

            citation_list = []
            if articles := metadata.get("articles"):
                for article in articles:
                    citation_obj = {"@type": "ScholarlyArticle"}
                    if title := article.get("title"):
                        citation_obj["name"] = title
                    if doi := article.get("doi"):
                        citation_obj["doi"] = doi
                    if journal_name := (article.get("journal") or {}).get("name"):
                        citation_obj["journalName"] = journal_name
                    if url := article.get("url"):
                        citation_obj["url"] = url
                    if citation_obj:
                        citation_list.append(citation_obj)

            if categories := metadata.get("categories"):
                category_list = []
                for category in categories:
                    if label := category.get("label"):
                        category_list.append(label)
                output["keywords"] = category_list

            if publish_date := metadata.get("publish_date"):
                output["datePublished"] = parser.parse(publish_date).strftime("%Y-%m-%d")

            # Same text as the landing page's citation (JSON-LD citation.text); left out if a part is missing.
            if (
                credit_names
                and all(credit_names)
                and (dataset_version := metadata.get("version"))
                and all(output.get(key) for key in ("datePublished", "name", "doi"))
            ):
                output["creditText"] = (
                    f"{'; '.join(credit_names)} ({output['datePublished'][:4]}), '{output['name']}', "
                    f"Mendeley Data, v{dataset_version}, http://doi.org/{output['doi']}"
                )

            is_related_to = []
            article_dois = {citation["doi"].lower() for citation in citation_list if "doi" in citation}
            if related_links := metadata.get("related_links"):
                for link in related_links:
                    link_url = link.get("href") or link.get("url")
                    # A doi.org link to an articles[] paper repeats it.
                    if link_url and link_url.lower().split("doi.org/")[-1] in article_dois:
                        continue
                    # A related link is not necessarily an article, and Mendeley's
                    # own link type ("html", "pdf", ...) is not a schema @type, so
                    # keep it in additionalType.
                    link_obj = {"@type": "CreativeWork"}
                    if link_type := link.get("type"):
                        link_obj["additionalType"] = link_type
                    if link_url:
                        link_obj["url"] = link_url
                    # derived_from and source_of stay in citation: the landing page and
                    # Mendeley's DataCite export state their direction oppositely.
                    if link.get("rel") == "related_to":
                        is_related_to.append(link_obj)
                    else:
                        citation_list.append(link_obj)
            if citation_list:
                output["citation"] = citation_list
            if is_related_to:
                output["isRelatedTo"] = is_related_to

            if created_on := metadata.get("created_on"):
                output["dateCreated"] = parser.parse(created_on).strftime("%Y-%m-%d")

            if modified_on := metadata.get("modified_on"):
                output["dateModified"] = parser.parse(modified_on).strftime("%Y-%m-%d")

            # The API flags only embargoed and confidential datasets. embargo_date stays set after
            # the embargo ends. Confidential datasets (files by request to the author) are Restricted.
            embargo_date = metadata.get("embargo_date")
            if embargo_date and parser.parse(embargo_date).date() >= datetime.now(timezone.utc).date():
                output["conditionsOfAccess"] = "Embargoed"
            elif metadata.get("confidential"):
                output["conditionsOfAccess"] = "Restricted"
            else:
                output["conditionsOfAccess"] = "Open"
                output["isAccessibleForFree"] = True

            if links := metadata.get("links"):
                output["url"] = links["view"]
                output["includedInDataCatalog"]["archivedAt"] = links["view"]
            if repository := metadata.get("repository"):
                output["sdPublisher"] = {"@type": "DataCatalog", "name": repository["name"]}

            if license_info := metadata.get("data_licence"):
                output["license"] = license_info.get("url")

            if funders := metadata.get("funders"):
                funding = []
                for funder in funders:
                    funding_entry = {"@type": "MonetaryGrant"}

                    funder_info = {"@type": "Organization"}
                    if name := funder.get("name"):
                        funder_info["name"] = name
                    if identity := funder.get("identity"):
                        funder_info["identifier"] = CROSSREF_FUNDER_URL.sub("", identity)

                    if funder_info:
                        funding_entry["funder"] = funder_info

                    if grant_id := funder.get("grant_id"):
                        funding_entry["identifier"] = grant_id

                    if funding_entry:
                        funding.append(funding_entry)

                if funding:
                    output["funding"] = funding

            yield output

    logger.info("Finished Retrieving Metadata Sources. Total Metadata Sources: %s", url_count)
    if missing:
        logger.warning("%s of the %s listed datasets gave no record", missing, len(urls))
    if missing > MAX_MISSING * len(urls):
        raise RuntimeError(f"{missing} of the {len(urls)} listed datasets gave no record")
