import json
import logging
import math
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import dateutil.parser as parser
import requests
from requests.adapters import HTTPAdapter
from requests.packages.urllib3.util.retry import Retry
from sickle import Sickle
from sickle.oaiexceptions import OAIError

# used to test single record
# record = sickle.GetRecord(
#     identifier='doi:10.17632/s6y4yzssy6.1', metadataPrefix='datacite')
# properties = ['creator', 'title', 'publisher', 'description', 'subject',
#               'contributor', 'type', 'identifier', 'rights', 'relation', 'date']
# publishers = ['Mendeley Data', 'Elsevier BV',
#               'San Raffaele Open Research Data Repository', 'Teesside University', 'MURI/AUSMURI Project', 'University of La Laguna', 'Simon Bolivar University', 'Bicocca Open Archive Research Data', 'University of Canberra', 'University of Nottingham Ningbo China', 'Meiji University']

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
    global url_count, session
    url_count += 1
    if url_count % 1000 == 0:
        logger.info(f"Retrieved {url_count} Metadata Sources")
    try:
        response = session.get(url, timeout=60)
        response.raise_for_status()
        return response
    except requests.exceptions.RequestException as e:
        logger.error(f"Error retrieving URL {url}: {e}")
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
                (
                    urls.append(
                        "https://data.mendeley.com/api/datasets-v2/datasets/"
                        + relation[0].split("/")[-1]
                        + "?fields=repository.*"
                    )
                )

        except StopIteration:
            logger.info("Finished Retrieving ids. Total ids: %s", count)
            # if StopIteration is raised, break from loop
            break

    logger.info("Retrieving Metadata Sources")

    # After we have the ids we use the function declared above and map the list of ids we've obtained from the OAI-PMH and ping their api for metadata.
    with ThreadPoolExecutor(max_workers=3) as pool:
        response_list = list(pool.map(get_url, urls))
        # TODO RESPONSE_LIST IS WHAT WE WANT TO CACHE

    logger.info("Finished Retrieving Metadata Sources. Total Metadata Sources: %s", url_count)

    logger.info("Parsing records")

    # Finally we handle the transformations after retrieving all the metadata.
    for response in response_list:
        if response and response.status_code == 200:
            metadata_count += 1
            if metadata_count % 1000 == 0:
                logger.info(f"Parsed {metadata_count} records")
            metadata = json.loads(response.text)
            output = {
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "Mendeley Data",
                    "versionDate": datetime.today().isoformat(),
                    "url": "https://data.mendeley.com/",
                },
                "@type": "Dataset",
            }
            if mendeley_id := metadata.get("id"):
                output["identifier"] = mendeley_id
                output["_id"] = "Mendeley_" + mendeley_id
            if doi := metadata.get("doi"):
                output["doi"] = doi["id"]
            if name := metadata.get("name"):
                output["name"] = name
            if description := metadata.get("description"):
                output["description"] = description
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
                    if orcid_id := (contributor.get("orcid_id") or "").strip():
                        author_obj["identifier"] = (
                            orcid_id if orcid_id.startswith("http") else "https://orcid.org/" + orcid_id
                        )
                    institution = contributor.get("institution") or {}
                    if institution_name := institution.get("name"):
                        author_obj["affiliation"] = {"@type": "Organization", "name": institution_name}
                        if ror_id := (institution.get("ror_id") or "").strip():
                            author_obj["affiliation"]["identifier"] = (
                                ror_id if ror_id.startswith("http") else "https://ror.org/" + ror_id
                            )
                    authors.append(author_obj)
                output["author"] = authors
            if files := metadata.get("files"):
                distribution_obj = {"@type": "DataDownload"}
                for file in files:
                    if filename := file.get("filename"):
                        distribution_obj["name"] = filename
                    if content_details := file.get("content_details"):
                        if content_type := content_details.get("content_type"):
                            distribution_obj["encodingFormat"] = content_type
                        # content_details.size is in bytes.
                        if content_size := format_size(content_details.get("size")):
                            distribution_obj["contentSize"] = content_size
                        if created_date := content_details.get("created_date"):
                            distribution_obj["dateModified"] = parser.parse(created_date).strftime("%Y-%m-%d")
                        if download_url := content_details.get("download_url"):
                            distribution_obj["contentUrl"] = download_url
                    if metrics := content_details.get("metrics"):
                        if downloads := metrics.get("downloads"):
                            distribution_obj["aggregateRating"] = {
                                "@type": "AggregateRating",
                                "reviewCount": downloads,
                                "reviewAspect": "downloads",
                            }
                        if previews := metrics.get("previews"):
                            distribution_obj["aggregateRating"] = {
                                "@type": "AggregateRating",
                                "reviewCount": previews,
                                "reviewAspect": "downloads",
                            }
                output["distribution"] = distribution_obj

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

            # Same text as the landing page's citation (JSON-LD citation.text).
            credit_names = [
                ", ".join(part for part in (contributor.get("last_name"), contributor.get("first_name")) if part)
                for contributor in metadata.get("contributors") or []
            ]
            dataset_name = metadata.get("name")
            dataset_version = metadata.get("version")
            doi_id = (metadata.get("doi") or {}).get("id")
            if credit_names and all(credit_names) and dataset_name and publish_date and dataset_version and doi_id:
                output["creditText"] = (
                    f"{'; '.join(credit_names)} ({parser.parse(publish_date).year}), '{dataset_name}', "
                    f"Mendeley Data, v{dataset_version}, http://doi.org/{doi_id}"
                )

            is_related_to = []
            if related_links := metadata.get("related_links"):
                for link in related_links:
                    link_url = link.get("href") or link.get("url")
                    # Links to the dataset's own draft redirect to the Mendeley sign-in page.
                    if link_url and f"/datasets/{mendeley_id}/draft" in link_url:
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
            # the embargo ends. Confidential datasets (files by request to the author) get no value.
            embargo_date = metadata.get("embargo_date")
            if embargo_date and parser.parse(embargo_date).date() >= datetime.now(timezone.utc).date():
                output["conditionsOfAccess"] = "Embargoed"
            elif not metadata.get("confidential"):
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
                        funder_info["identifier"] = identity

                    if funder_info:
                        funding_entry["funder"] = funder_info

                    if grant_id := funder.get("grant_id"):
                        funding_entry["identifier"] = grant_id

                    if funding_entry:
                        funding.append(funding_entry)

                if funding:
                    output["funding"] = funding

            yield output
