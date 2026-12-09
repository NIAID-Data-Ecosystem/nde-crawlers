import datetime
import logging
import math
import time

import dateutil.parser
import requests
from requests.adapters import HTTPAdapter
from urllib3.util import Retry

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

from sample import add_aggregate_element, add_project_terms, get_samples, insert_value, parse_sample

# Every NODE endpoint answers 200 with {"msg", "code", "data"}, including for an
# unknown project (data is just empty). A transient backend error still answers
# 200 but drops "data" entirely, which the session's Retry cannot see because
# the status is fine. Left unguarded that raised KeyError partway through and
# discarded a multi-hour crawl, so it is retried like any transport failure.
API_TIMEOUT = 120
API_RETRIES = 4
API_BACKOFF = 15


def author_key(author):
    """A Person's names and affiliation, case-folded."""
    names = (author.get("givenName"), author.get("familyName"), (author.get("affiliation") or {}).get("name"))
    return tuple(str(name or "").casefold() for name in names)


def add_author(output, author):
    """Add a Person to output's authors unless one that differs only in letter case is there."""
    authors = output.get("author", [])
    if author_key(author) not in {author_key(a) for a in (authors if isinstance(authors, list) else [authors])}:
        insert_value(output, "author", author)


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


def make_session_with_retries(total=3, backoff_factor=1, status_forcelist=(429,500,502,503,504), allow_post=True, pool_maxsize=10):
    allowed = frozenset(["HEAD", "GET", "OPTIONS"])
    if allow_post:
        allowed = allowed.union(["POST"])
    retry = Retry(
        total=total,
        backoff_factor=backoff_factor,
        status_forcelist=status_forcelist,
        allowed_methods=allowed,
        raise_on_status=False
    )
    adapter = HTTPAdapter(pool_connections=10, pool_maxsize=pool_maxsize, max_retries=retry)
    session = requests.Session()
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    session.headers.update({
        "User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0.0.0 Safari/537.36",
        "Accept": "application/json, text/plain, */*",
        "Connection": "keep-alive",
    })
    return session


def api_data(session, url, json_payload=None, params=None):
    """Call a NODE endpoint and return its `data` envelope, retrying error responses."""
    last_error = None
    for attempt in range(1, API_RETRIES + 1):
        try:
            if json_payload is not None:
                response = session.post(url, json=json_payload, timeout=API_TIMEOUT)
            else:
                response = session.get(url, params=params, timeout=API_TIMEOUT)
            response.raise_for_status()
            body = response.json()
            if not isinstance(body, dict) or body.get("data") is None:
                raise ValueError(f"no 'data' in response: {str(body)[:200]}")
            return body["data"]
        except (requests.exceptions.RequestException, ValueError) as error:
            last_error = error
            if attempt < API_RETRIES:
                wait = API_BACKOFF * attempt
                logger.warning(
                    "Attempt %d/%d failed for %s: %s - retrying in %ds", attempt, API_RETRIES, url, error, wait
                )
                time.sleep(wait)
    raise last_error


def get_ids(session):
    url = "https://www.biosino.org/node/api/app/browse/search"
    page_num = 1
    payload = {
      "queryWord": "",
      "advQueryWord": "",
      "sortKey": "modifiedDate",
      "sortType": "desc",
      "pageNum": page_num,
      "pageSize": 100,
      "leftStatQueries": [
        {"type": "Level", "name": "project", "treeRefId": "0_lsTree__Level"}
      ]
    }

    data = api_data(session, url, json_payload=payload)
    pages = data["pageInfo"]["totalPages"]
    logger.info(f"Total pages to crawl: {pages + 1}")
    for page in range(1, pages + 1):
        logger.info(f"Crawling page {page} of {pages}")
        payload["pageNum"] = page
        data = api_data(session, url, json_payload=payload)
        for project in data["pageInfo"]["content"]:
            yield project["id"]

def get_data_list(session, project_id):
    url = "https://www.biosino.org/node/api/app/browseDetail/getDataList"
    page_num = 1
    payload = {
        "type": "project",
        "typeNo": project_id,
        "sortKey": "",
        "sortType": "",
        "pageNum": page_num,
        "pageSize": 100,
    }

    data = api_data(session, url, json_payload=payload)
    total = data["total"]
    pages = total // 100 + (1 if total % 100 > 0 else 0)
    for page in range(1, pages + 1):
        payload["pageNum"] = page
        logger.info(f"Crawling data ids for project {project_id}, page {page} of {pages}")
        page_data = api_data(session, url, json_payload=payload)
        for entry in page_data["list"]:
            yield entry

def parse():
    with make_session_with_retries() as session:
        count = 0
        for project_id in get_ids(session):
            logger.info(f"Processing project ID: {project_id}")
            count += 1
            general_info = api_data(
                session, f"https://www.biosino.org/node/api/app/project/getGeneralInfo/{project_id}"
            )
            author_info = api_data(session, f"https://www.biosino.org/node/api/app/project/getAuthorInfo/{project_id}")
            _id = general_info["projectNo"]
            url = f"https://www.biosino.org/node/project/detail/{_id}"
            output = {
                "@context": "http://schema.org/",
                "@type": "Dataset",
                "_id": "node_" + _id.casefold(),
                "identifier": _id,
                "url": url,
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "National Omics Data Encyclopedia (NODE)",
                    "url": "https://www.biosino.org/node/home",
                    "versionDate": datetime.date.today().isoformat(),
                    "archivedAt": url,
                },
                "conditionsOfAccess": "Open",
                "creditText": (
                    f"After successfully submitting your data to NODE, we recommend using the following wording to describe the data deposition in your manuscript: "
                    f"All data are accessible in NODE (https://www.biosino.org/node) with the accession number {_id} or through the URL: https://www.biosino.org/node/project/detail/{_id}. "
                    f"Please cite the following publication: Advances in multi-omics big data sharing platform research. Chinese Bulletin of Life Sciences. 2023, 35(12): 1553-1560. "
                    f"DOI: [10.13376/j.cbls/2023169](https://lifescience.sinh.ac.cn/article.php?id=3716)"
                )
            }

            for data in get_data_list(session, project_id):
                distribution = {"@type": "DataDownload"}
                if name := data.get("name"):
                    distribution["name"] = name
                if _id := data.get("datNo"):
                    distribution["identifier"] = _id
                    if data.get("security").casefold() == "public":
                        distribution["contentUrl"] = f"https://www.biosino.org/node/download/node/data/public/{_id}"
                    else:
                        output["conditionsOfAccess"] = "Restricted"
                if content_size := format_size(data.get("fileSize")):  # fileSize is in bytes
                    distribution["contentSize"] = content_size
                if encoding_format := data.get("dataType"):
                    distribution["encodingFormat"] = encoding_format

                insert_value(output, "distribution", distribution)


            if name := general_info.get("name"):
                insert_value(output, "name", name)

            if description := general_info.get("description"):
                insert_value(output, "description", description)

            if publishes := general_info.get("publishes"):
                if not isinstance(publishes, list):
                    publishes = [publishes]
                for publish in publishes:
                    if pmid := publish.get("pmid"):
                        if "pmids" not in output:
                            output["pmids"] = pmid
                        else:
                            output["pmids"] += f", {pmid}"
                    elif doi := publish.get("doi"):
                        insert_value(output, "citation", {"@type": "ScholarlyArticle", "doi": doi})

            author = {}
            if given_name := author_info.get("firstName"):
                insert_value(author, "givenName", given_name)
            if family_name := author_info.get("lastName"):
                insert_value(author, "familyName", family_name)
            if name := author_info.get("orgName"):
                insert_value(author, "affiliation", {"@type": "Organization", "name": name})
            if author:
                author["@type"] = "Person"
                add_author(output, author)

            table_info = api_data(
                session, f"https://www.biosino.org/node/api/app/project/getExpAndSampleTable/{project_id}"
            )

            def get_list_page(params):
                """A page of the project's samples or experiments: the `data` of getExpAndSampleList"""
                return api_data(
                    session, "https://www.biosino.org/node/api/app/project/getExpAndSampleList", params=params
                )

            s = {
                "@type": "SampleCollection",
                "itemListElement": [],
                "aggregateElement": {"@type": "Sample"},
                "numberOfItems": {"@type": "QuantitativeValue", "value": 0, "unitText": "sample"},
            }
            dates_published = []
            for sample in get_samples(get_list_page, table_info, project_id):
                parsed_sample = parse_sample(sample)
                if parsed_sample:
                    parsed_sample["isBasisFor"] = {
                        "@type": "Dataset",
                        "identifier": output.get("identifier"),
                        "url": output.get("url"),
                    }
                    if output.get("name"):
                        parsed_sample["isBasisFor"]["name"] = output["name"]
                    parsed_sample["creditText"] = output["creditText"]
                    # Open means every file of the project is public; Restricted says nothing about this sample's.
                    if output["conditionsOfAccess"] == "Open":
                        parsed_sample["conditionsOfAccess"] = "Open"

                    yield parsed_sample

                    s["itemListElement"].append(
                        {
                            "@type": "Sample",
                            "identifier": parsed_sample.get("identifier"),
                            "url": parsed_sample.get("url"),
                            "_id": parsed_sample.get("_id"),
                        }
                    )
                    s["numberOfItems"]["value"] += 1
                    add_aggregate_element(s["aggregateElement"], parsed_sample)
                    add_project_terms(output, parsed_sample)
                    if date_published := parsed_sample.get("datePublished"):
                        dates_published.append(date_published)

            if s.get("itemListElement"):
                output["sample"] = s
            if dates_published:
                output["datePublished"] = min(dates_published)

            if table_info.get("expTables"):
                for exp_table in table_info["expTables"]:
                    data_type = exp_table["type"]

                    def get_experiment_page(page):
                        data = get_list_page(
                            {
                                "projectNo": project_id,
                                "type": "experiment",
                                "dataType": data_type,
                                "total": 0,
                                "pageNum": page,
                                "pageSize": 100,
                                "sortKey": "expNo",
                                "sortType": "asc",
                            }
                        )
                        exp_table_data = data.get("expTableData") if isinstance(data, dict) else None
                        if not isinstance(exp_table_data, dict):
                            raise RuntimeError(
                                f"Unexpected NODE experiment response for project {project_id}, "
                                f"data type {data_type!r}, page {page}: {data}"
                            )
                        return exp_table_data

                    exp_table_data = get_experiment_page(1)
                    pages = exp_table_data["totalPages"]
                    for page in range(1, pages + 1):
                        logger.info(f"Crawling experiment info page {page} of {pages} for project {project_id}")
                        if page > 1:
                            exp_table_data = get_experiment_page(page)
                        for exp in exp_table_data.get("content", []):
                            if exp_type := exp.get("expType"):
                                insert_value(output, "keywords", exp_type)

                            if date_created := exp.get("createDate"):
                                try:
                                    date_created = dateutil.parser.parse(date_created).date().isoformat()
                                    insert_value(output, "dateCreated", date_created)
                                except (ValueError, TypeError):
                                    logger.info(f"Failed to parse date: {date_created} for project {project_id}")

                            if date_modified := exp.get("updateDate"):
                                try:
                                    date_modified = dateutil.parser.parse(date_modified).date().isoformat()
                                    insert_value(output, "dateModified", date_modified)
                                except (ValueError, TypeError):
                                    logger.info(f"Failed to parse date: {date_modified} for project {project_id}")

                            if submitter := exp.get("submitter"):
                                author = {}
                                if given_name := submitter.get("firstName"):
                                    insert_value(author, "givenName", given_name)
                                if family_name := submitter.get("lastName"):
                                    insert_value(author, "familyName", family_name)
                                if name := submitter.get("orgName"):
                                    insert_value(author, "affiliation", {"@type": "Organization", "name": name})
                                if author:
                                    author["@type"] = "Person"
                                    add_author(output, author)

                            # library_selection (PCR, RANDOM, cDNA, ...) is how fragments were selected, not a technique.
                            if attributes := exp.get("attributes"):
                                if name := attributes.get("library_strategy"):
                                    insert_value(output, "measurementTechnique", {"@type": "DefinedTerm", "name": name})
                                if name := attributes.get("platform"):
                                    insert_value(output, "measurementTechnique", {"@type": "DefinedTerm", "name": name})

            if date_created := output.get("dateCreated"):
                if not isinstance(date_created, list):
                    date_created = [date_created]
                date_created.sort()
                date_created = datetime.datetime.fromisoformat(date_created[0]).date().isoformat()
                output["dateCreated"] = date_created

            if date_modified := output.get("dateModified"):
                if not isinstance(date_modified, list):
                    date_modified = [date_modified]
                date_modified.sort()
                date_modified = datetime.datetime.fromisoformat(date_modified[-1]).date().isoformat()
                output["dateModified"] = date_modified

            yield output
        logger.info(f"Total documents processed: {count}")
