import datetime
import html
import logging
import re
import time
from urllib.parse import parse_qs, urlparse

import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

WEBAPP_URL = "https://veupathdb.org/veupathdb"
TAG_PATTERN = re.compile(r"</?[a-zA-Z][^>]*>")
ACCESSION_PATTERN = re.compile(
    r"^(PRJ[DEN][A-Z]\d+|GC[AF]_\d+(?:\.\d+)?|G(?:SE|PL|DS)\d+|[DES]R[APRSX]\d+|SAM[DEN][A-Z]?\d+|[AE]-[A-Z]{4}-\d+)$"
)
# URL paths of data files, as opposed to pages
DATA_FILE_PATTERN = re.compile(r"\.(fasta|fa|fna|faa|gff3?|gtf|tsv|csv|txt|xlsx?|zip|gz|tgz|tar|bz2)$", re.IGNORECASE)
# Version strings that start with a date: 2011-09-02, 2015_05_29, 2009-11, 06-2020 or 2004, optionally followed by a
# _tag such as _fromEbi or _gus4
VERSION_DATE_PATTERN = re.compile(
    r"^(?:(?P<year>(?:19|20)\d{2})(?:[-_](?P<month>\d{1,2})(?:[-_](?P<day>\d{1,2}))?)?"
    r"|(?P<month_first>\d{1,2})-(?P<year_last>(?:19|20)\d{2}))(?:_|$)"
)


def _strip_tags(text):
    return html.unescape(TAG_PATTERN.sub("", text)).strip()


def _version_date(version):
    """Date `version` starts with, as YYYY-MM-DD, YYYY-MM or YYYY at the precision given; None if it has none."""
    match = VERSION_DATE_PATTERN.match(version or "")
    if not match:
        return None
    year = int(match["year"] or match["year_last"])
    month = match["month"] or match["month_first"]
    if match["day"]:
        try:
            return datetime.date(year, int(month), int(match["day"])).isoformat()
        except ValueError:
            return None
    if month:
        return f"{year:04d}-{int(month):02d}" if 1 <= int(month) <= 12 else None
    return f"{year:04d}"


def _accession(url):
    """Accession in the last path segment or the acc/term query parameter of `url`, if any."""
    parsed = urlparse(url)
    query = parse_qs(parsed.query)
    candidates = parsed.path.rstrip("/").split("/")[-1:] + query.get("acc", []) + query.get("term", [])
    return next((candidate for candidate in candidates if ACCESSION_PATTERN.match(candidate)), None)


# The whole source arrives in one large response, so a dropped connection or an
# HTML error page loses the entire crawl. `requests` has no default timeout,
# which turns a stall into an indefinite hang.
REQUEST_TIMEOUT = 300
MAX_RETRIES = 4
RETRY_BACKOFF = 30


def _get_with_retries(url, timeout=REQUEST_TIMEOUT, retries=MAX_RETRIES):
    """GET `url`, retrying transport errors and any response that is not JSON."""
    last_error = None
    for attempt in range(1, retries + 1):
        try:
            response = requests.get(url, timeout=timeout)
            response.raise_for_status()
            # VEuPathDB answers with an HTML error page on a bad day; json()
            # would raise far away from here with no indication of the cause.
            content_type = response.headers.get("Content-Type", "")
            if "json" not in content_type.lower():
                raise ValueError(f"expected JSON, got Content-Type {content_type!r}")
            return response
        except (requests.exceptions.RequestException, ValueError) as error:
            last_error = error
            # A 4xx means the request itself is wrong (VEuPathDB 400s an unknown
            # attribute), so retrying it just delays the real error.
            status = getattr(getattr(error, "response", None), "status_code", None)
            if status is not None and 400 <= status < 500:
                break
            if attempt < retries:
                wait = RETRY_BACKOFF * attempt
                logger.warning(
                    "Attempt %d/%d failed for VEuPathDB: %s - retrying in %ds", attempt, retries, error, wait
                )
                time.sleep(wait)
    raise last_error


def record_generator():
    # API call that returns a list of all available data records
    api_command = 'https://veupathdb.org/veupathdb/service/record-types/dataset/searches/AllDatasets/reports/standard?reportConfig={"attributes":["primary_key","organism_prefix","eupath_release","newcategory","summary","contact","wdk_weight","version","institution","build_number_introduced","pmids_download","release_policy","short_attribution","type","genecount","description","short_display_name"],"tables":["Publications","Contacts","GenomeHistory","DatasetHistory","Version","References","HyperLinks","GeneTypeCounts","TranscriptTypeCounts","AssociatedDatasets"],"attributeFormat":"text"}'
    # send and retrieve request call
    request = _get_with_retries(api_command)
    json_records = request.json()
    logging.info("[INFO] processing %s records...." % len(json_records["records"]))
    dataset_names = {record["id"][0]["value"]: _strip_tags(record["displayName"]) for record in json_records["records"]}
    # paginate through records
    for _record_dict in json_records["records"]:
        # add custom values to the record
        _record_dict.update(
            {
                "_id": _record_dict["id"][0]["value"],
                "@type": "Dataset",
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "Eukaryotic Pathogen, Vector and Host Informatics Resource (VEuPathDB)",
                    "url": "https://veupathdb.org/veupathdb/app",
                    "versionDate": datetime.date.today().isoformat(),
                    "archivedAt": "https://veupathdb.org/veupathdb/app/record/dataset/"
                    + _record_dict["id"][0]["value"],
                },
                "url": "https://veupathdb.org/veupathdb/app/record/dataset/" + _record_dict["id"][0]["value"],
            }
        )

        # set name to records.displayName
        _record_dict["name"] = _strip_tags(_record_dict["displayName"])
        # set identifier to records.id.value
        _record_dict["identifier"] = _record_dict["id"][0]["value"]

        # get pmid for, set as string for helper function
        pmids_list = [_dict.pop("pmid") for _dict in _record_dict["tables"]["Publications"]]
        if pmids_list:
            if len(pmids_list) == 1:
                _record_dict["pmids"] = pmids_list[0]
            else:
                _record_dict["pmids"] = ",".join(pmids_list)

        # attributes
        # summary is kept ahead of description unless description already contains it
        summary = _record_dict["attributes"].pop("summary") or ""
        description = _record_dict["attributes"].pop("description") or ""
        if " ".join(_strip_tags(summary).split()) in " ".join(_strip_tags(description).split()):
            summary = ""
        if description := "\n\n".join(part for part in (summary, description) if part):
            _record_dict["description"] = description

        if technique := _record_dict["attributes"].pop("type"):
            _record_dict["measurementTechnique"] = {"@type": "DefinedTerm", "name": technique}
        if newcategory := _record_dict["attributes"].pop("newcategory"):
            _record_dict["keywords"] = [newcategory]

        if short_name := _strip_tags(_record_dict["attributes"].pop("short_display_name") or ""):
            if short_name != _record_dict["name"]:
                _record_dict["alternateName"] = short_name
        # `project_id` named the component site (PlasmoDB, ToxoDB, ...). Those
        # merged into UniDB and the attribute was retired, so this is only set
        # if VEuPathDB ever brings it back rather than inventing a publisher.
        if project_id := _record_dict["attributes"].pop("project_id", None):
            _record_dict["sdPublisher"] = {"@type": "DataCatalog", "name": project_id}
        if credit_text := _record_dict["attributes"].pop("short_attribution"):
            _record_dict["creditText"] = credit_text

        if release_policy := _record_dict["attributes"].pop("release_policy"):
            _record_dict["usageInfo"] = {"@type": "CreativeWork", "description": _strip_tags(release_policy)}

        # tables.Contacts; empty affiliations are omitted
        authors = []
        for _dict in _record_dict["tables"]["Contacts"]:
            author = {"@type": "Person", "name": _dict.pop("contact_name")}
            if affiliation := (_dict.pop("affiliation") or "").strip():
                author["affiliation"] = {"@type": "Organization", "name": affiliation}
            authors.append(author)
        _record_dict["author"] = authors

        date_updated = _version_date(_record_dict["attributes"]["version"])

        # tables.GenomeHistory
        release_dates = [hit["release_date"] for hit in _record_dict["tables"]["GenomeHistory"]]
        # if multiple dates passed, keep the most recent date
        if release_dates:
            try:
                iso_list = [datetime.datetime.strptime(d, "%Y-%m-%d").date().isoformat() for d in release_dates]
                if date_updated:
                    iso_list.append(date_updated)
                date_updated = sorted(iso_list)[-1]
            except Exception:
                logging.debug("[INFO] BAD DATE FROM _record_dict['tables']['Version']: %s" % release_dates)

        if date_updated:
            _record_dict["dateModified"] = date_updated

        # tables.Version
        published_dates = [_version_date(hit["version"]) for hit in _record_dict["tables"]["Version"]]
        if published_dates and all(published_dates):
            _record_dict["datePublished"] = min(published_dates)

        # organism "ALL" marks reference resources that span all organisms
        species = [
            {"@type": "DefinedTerm", "name": hit["organism"]}
            for hit in _record_dict["tables"]["Version"]
            if hit["organism"] and hit["organism"] != "ALL"
        ]
        if species:
            _record_dict["species"] = species

        # tables.HyperLinks: data files go to distribution, VEuPathDB dataset pages to isRelatedTo, other links to
        # isBasedOn; empty and malformed URLs are dropped
        # tables.GenomeHistory: the current INSDC assembly
        is_based_on = []
        distribution = []
        linked_datasets = []
        for hit in _record_dict["tables"]["HyperLinks"]:
            url = (hit["url"] or "").strip()
            parsed = urlparse(url)
            if parsed.scheme not in ("http", "https", "ftp") or not parsed.netloc:
                continue
            name = _strip_tags(hit["text"] or "")
            if "/record/dataset/" in parsed.path:
                linked_datasets.append(parsed.path.rstrip("/").split("/")[-1])
            elif DATA_FILE_PATTERN.search(parsed.path):
                download = {"@type": "DataDownload", "contentUrl": url}
                if name:
                    download["name"] = name
                distribution.append(download)
            else:
                work = {"@type": "CreativeWork", "url": url}
                if name:
                    work["name"] = name
                if accession := _accession(url):
                    work["identifier"] = accession
                is_based_on.append(work)
        if distribution:
            _record_dict["distribution"] = distribution
        assemblies = [
            hit
            for hit in _record_dict["tables"]["GenomeHistory"]
            if re.match(r"^GC[AF]_\d+", hit["genome_version"] or "")
        ]
        if assemblies:
            assembly = max(assemblies, key=lambda hit: hit["release_date"] or "")
            if assembly["genome_version"] not in {work.get("identifier") for work in is_based_on}:
                work = {"@type": "CreativeWork", "identifier": assembly["genome_version"]}
                if (assembly["assembly_url"] or "").startswith("http"):
                    work["url"] = assembly["assembly_url"]
                is_based_on.append(work)
        if is_based_on:
            _record_dict["isBasedOn"] = is_based_on

        # tables.AssociatedDatasets, then HyperLinks dataset pages of datasets VEuPathDB still lists
        related = {}
        for hit in _record_dict["tables"]["AssociatedDatasets"]:
            dataset_id = hit["associated_dataset_id"]
            if dataset_id and dataset_id != _record_dict["identifier"] and dataset_id not in related:
                related[dataset_id] = {
                    "@type": "Dataset",
                    "identifier": dataset_id,
                    "url": f"{WEBAPP_URL}/app/record/dataset/{dataset_id}",
                }
                if hit["display_name"]:
                    related[dataset_id]["name"] = _strip_tags(hit["display_name"])
        for dataset_id in linked_datasets:
            if dataset_id in dataset_names and dataset_id != _record_dict["identifier"] and dataset_id not in related:
                related[dataset_id] = {
                    "@type": "Dataset",
                    "identifier": dataset_id,
                    "url": f"{WEBAPP_URL}/app/record/dataset/{dataset_id}",
                    "name": dataset_names[dataset_id],
                }
        if related:
            _record_dict["isRelatedTo"] = list(related.values())

        # table.GeneTypeCounts
        # TODO DO WE NEED THIS?
        # gene_counts = [hit["gene_count"] for hit in _record_dict["tables"]["GeneTypeCounts"]]
        gene_refs = [hit["gene_type"] for hit in _record_dict["tables"]["GeneTypeCounts"]]
        if gene_refs:
            _record_dict["variableMeasured"] = {"@type": "DefinedTerm", "name": gene_refs[0]}

        # set conditionsOfAccess and isAccessibleForFree
        _record_dict["conditionsOfAccess"] = "Closed"
        _record_dict["isAccessibleForFree"] = True

        # remove
        _record_dict.pop("recordClassName")
        _record_dict.pop("tableErrors")
        _record_dict.pop("displayName")
        _record_dict.pop("id")
        _record_dict.pop("attributes")
        _record_dict.pop("tables")

        yield _record_dict
