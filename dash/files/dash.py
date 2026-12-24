"""NICHD Data and Specimen Hub (DASH).

DASH moved to a BRICS platform in December 2026. Its public metadata is in:

- the dataset list at /explore/dataset, rendered as HTML, 100 datasets a page,
  which gives each dataset's id and its study's id;
- /gateway/repository-api/dash/public/studyDetails?studyId=<study id>;
- /gateway/repository-api/dash/public/datasetDetails?datasetId=<dataset id>;
- the "Publications from DASH Data Reuse" table at /resource/publications,
  which gives the studies' `citedBy`.

Each DASH dataset becomes one NDE Dataset carrying its study's metadata, with
the study as `isPartOf` and the study's other datasets as `isRelatedTo`.
Dataset and study ids are the ones in DASH's /dataset/<id> and /study/<id>
URLs, which the move kept.
"""

import datetime
import html
import logging
import re

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s", level=logging.INFO, datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger("nde-logger")

BASE_URL = "https://dash.nichd.nih.gov"
GATEWAY = f"{BASE_URL}/gateway/repository-api/dash/public"
# The most datasets /explore/dataset lists on one page.
PAGE_SIZE = 100
MAX_RELATED = 100
# The share of the listed datasets that may give no record (no details, or a failed request).
MAX_MISSING = 0.01
CATALOG_NAME = "NICHD Data and Specimen Hub (NICHD DASH)"

DATASET_ITEM = re.compile(
    r'<div class="dash-data-item[^"]*" data-item-id="(\d+)">(.*?)(?=<div class="dash-data-item[^"]*" data-item-id=|\Z)',
    re.S,
)
STUDY_LINK = re.compile(r'href="/study/(\d+)"')
# The list's total, on its export button.
RESULT_COUNT = re.compile(r"Export ([\d,]+) Results")
PUBMED_URL = re.compile(r"pubmed(?:\.ncbi\.nlm\.nih\.gov)?/(\d+)", re.IGNORECASE)
PMC_ID = re.compile(r"PMC\d+")
DOI_URL = re.compile(r"doi\.org/(10\.\S+)", re.IGNORECASE)
NCT_ID = re.compile(r"NCT\d{8}", re.IGNORECASE)
# DASH's citation names every principal investigator ("Last, First; Last, First (2015). Title ..."),
# where the Principal Investigator(s) field often has only the first.
CITATION_AUTHORS = re.compile(r"^(.+?)\s*\(\d{4}\)\.")
# An e-mail address, with the brackets around it ("Name (address)") or the "to" that leads to it.
ADDRESS = r"[\w.+-]+@[\w-]+(?:\.[\w-]+)+"
EMAIL = re.compile(rf"\s*(?:\({ADDRESS}\)|(?:\bto\s+)?{ADDRESS})")
# Placeholders in the network and NICHD branch fields.
PLACEHOLDERS = {"N/A", "Other Initiatives"}
# Document types that describe the dataset's variables: they are part of it rather than its basis.
CODEBOOKS = {"codebook/variable dictionary", "variable information"}

# The reuse publications table: one row per publication, with the columns
# #, DASH Study, Title, Publication Citation, Authors and URL.
PUBLICATIONS_URL = f"{BASE_URL}/resource/publications"
PUBLICATION_ROW = re.compile(r'<tr class="table-row"[^>]*>(.*?)(?=<tr class="table-row"|</tbody>)', re.S)
TABLE_CELL = re.compile(r'<td class="filtertable-cell"[^>]*\bid="\(\d+,(\d+)\)"[^>]*>')
LINK = re.compile(r'href="(https?://[^"]+)"')

session = requests.Session()
session.mount(
    "https://",
    HTTPAdapter(max_retries=Retry(total=5, backoff_factor=2, status_forcelist=(429, 500, 502, 503, 504))),
)


def get_dataset_studies():
    """{dataset id: study id} for every dataset /explore/dataset lists.

    Raises when the pages hold fewer datasets than the list's own total, so that a page
    that fails part way through cannot pass for the end of the list.
    """
    datasets, seen = {}, set()
    total = None
    page = 0
    while True:
        response = session.get(
            f"{BASE_URL}/explore/dataset",
            params={"per_page": PAGE_SIZE, "page": page, "sort_by": "dataset_title"},
            timeout=120,
        )
        response.raise_for_status()
        if total is None and (count := RESULT_COUNT.search(response.text)):
            total = int(count.group(1).replace(",", ""))
        items = DATASET_ITEM.findall(response.text)
        if not items:
            break
        for dataset_id, item in items:
            seen.add(dataset_id)
            if study := STUDY_LINK.search(item):
                datasets.setdefault(dataset_id, study.group(1))
            else:
                logger.warning("Dataset %s lists no study, skipping", dataset_id)
        page += 1
    logger.info("Listed %s datasets on %s pages; DASH reports %s", len(seen), page, total)
    if total is None:
        logger.warning("Found no dataset total on the list pages")
    elif len(seen) < total:
        raise RuntimeError(f"The list pages held {len(seen)} of the {total} datasets DASH reports")
    return datasets


def _get_json(endpoint, **params):
    """The JSON a public gateway endpoint returns, or None when it has no such record."""
    response = session.get(f"{GATEWAY}/{endpoint}", params=params, headers={"Accept": "application/json"}, timeout=60)
    if response.status_code == 404:
        return None
    response.raise_for_status()
    return response.json()


def _cell_text(fragment):
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", fragment))).strip()


def get_reuse_publications():
    """{study id: [citedBy entry]} from the "Publications from DASH Data Reuse" table.

    One publication can list several studies. Without the page, the records just have no `citedBy`.
    """
    try:
        response = session.get(PUBLICATIONS_URL, timeout=120)
        response.raise_for_status()
    except requests.RequestException as error:
        logger.warning("Could not get DASH's reuse publications: %s", error)
        return {}

    publications = {}
    for row in PUBLICATION_ROW.findall(response.text):
        starts = list(TABLE_CELL.finditer(row))
        cells = {
            int(cell.group(1)): row[cell.end() : following.start() if following else len(row)]
            for cell, following in zip(starts, starts[1:] + [None])
        }
        studies = STUDY_LINK.findall(cells.get(1, ""))
        if not studies or not (title := _cell_text(cells.get(2, ""))):
            continue
        entry = {"@type": "CreativeWork", "name": title}
        if citation := _cell_text(cells.get(3, "")):
            entry["citation"] = citation
        links = [html.unescape(url) for url in LINK.findall(cells.get(5, "")) if "external-disclaimer" not in url]
        url_text = links[0] if links else _cell_text(cells.get(5, ""))
        if pmid := PUBMED_URL.search(url_text):
            entry["pmid"] = pmid.group(1)
            entry["url"] = links[0] if links else f"https://pubmed.ncbi.nlm.nih.gov/{pmid.group(1)}/"
        elif links:
            entry["url"] = links[0]
            if doi := DOI_URL.search(links[0]):
                entry["doi"] = doi.group(1)
        for study_id in dict.fromkeys(studies):
            publications.setdefault(study_id, []).append(entry)
    logger.info("Found reuse publications for %s studies", len(publications))
    return publications


def _text(value):
    """A value as stripped text, without the e-mail addresses in it: contacts' addresses are not published."""
    return EMAIL.sub("", str(value)).strip() if value is not None else ""


def _texts(value):
    """A value as a list of non-empty stripped strings."""
    values = value if isinstance(value, list) else [value]
    return [text for text in (_text(item) for item in values) if text]


def _date(value):
    """An ISO date from DASH's "March 8, 2010" or "2010-03-08", else None."""
    if not (text := _text(value)):
        return None
    for date_format in ("%B %d, %Y", "%Y-%m-%d"):
        try:
            return datetime.datetime.strptime(text, date_format).date().isoformat()
        except ValueError:
            continue
    logger.warning("Unparsed DASH date %r", text)
    return None


def _document(document):
    entry = {"@type": "CreativeWork", "name": _text(document.get("fileName"))}
    if document_type := _text(document.get("fileType")):
        entry["additionalType"] = {"@type": "DefinedTerm", "name": document_type}
    return entry


def _investigators(study):
    """The study's principal investigators: its PI field's names, then the others its citation names."""
    names = [name.strip() for value in _texts(study.get("Principal Investigator(s)")) for name in value.split(";")]
    names = [name for name in names if name]
    family_names = {name.split()[-1].lower() for name in names}
    if listed := CITATION_AUTHORS.match(_text(study.get("citation"))):
        for author in listed.group(1).split(";"):
            family, _, given = (part.strip() for part in author.partition(","))
            if family and given and family.split()[-1].lower() not in family_names:
                names.append(f"{given} {family}")
                family_names.add(family.split()[-1].lower())
    return names


def parse_study(study):
    """The NDE fields a study's datasets share."""
    details = study.get("studyDetails") or {}
    study_dict = {"name": _text(study.get("Study Name"))}

    if abbreviation := _text(study.get("Study Abbreviation")):
        study_dict["alternateName"] = abbreviation

    description = _text(study.get("Study Description"))
    population = study.get("population") or {}
    if population_description := _text(population.get("description")):
        description = f"{description} {population_description}".strip()
    if description:
        study_dict["description"] = description

    branch = _text(study.get("NICHD Division/Branch/Center"))
    if branch and branch not in PLACEHOLDERS:
        study_dict["funding"] = {
            "@type": "MonetaryGrant",
            "funder": {"@type": "Organization", "name": branch},
        }

    authors = [{"@type": "Person", "name": name} for name in _investigators(study)]
    authors += [
        {"@type": "Organization", "name": name}
        for name in _texts(study.get("Clinical Research Network Name"))
        if name not in PLACEHOLDERS
    ]
    if authors:
        study_dict["author"] = authors

    keywords = list(dict.fromkeys(_texts(details.get("Keywords")) + _texts(details.get("Topic"))))
    if keywords:
        study_dict["keywords"] = keywords

    if study_type := _text(details.get("Study Type")):
        study_dict["measurementTechnique"] = {"@type": "DefinedTerm", "name": study_type}

    # A few studies list several trials.
    if trial_urls := _texts(details.get("ClinicalTrials.gov URL")):
        study_dict["mainEntityOfPage"] = trial_urls[0] if len(trial_urls) == 1 else trial_urls
        nctids = list(dict.fromkeys(nctid.group(0).upper() for url in trial_urls if (nctid := NCT_ID.search(url))))
        if nctids:
            study_dict["nctid"] = nctids[0] if len(nctids) == 1 else nctids

    # The study's DASH DOI and the citation DASH asks for.
    citation = {"@type": "ScholarlyArticle"}
    if citation_text := _text(study.get("citation")):
        citation["name"] = citation_text
        study_dict["creditText"] = citation_text
    if doi := _text(study.get("DOI")):
        citation["doi"] = doi
    if len(citation) > 1:
        study_dict["citation"] = citation

    # Publications: PubMed and PMC ids go to the hub's citations stage, which builds their citations.
    pmids, pmcids = [], []
    for url in _texts(details.get("Publication URLs")):
        if pmid := PUBMED_URL.search(url):
            pmids.append(pmid.group(1))
        elif pmcid := PMC_ID.search(url):
            pmcids.append(pmcid.group(0))
    if pmids:
        study_dict["pmids"] = ",".join(dict.fromkeys(pmids))
    if pmcids:
        study_dict["pmcs"] = ",".join(dict.fromkeys(pmcids))

    temporal = []
    for period in study.get("timeLine") or []:
        period_type = _text(period.get("type"))
        temporal_type = "collection" if "collection" in period_type.lower() else "study date"
        interval = {"@type": "TemporalInterval", "temporalType": temporal_type}
        if start := _date(period.get("start")):
            interval["startDate"] = start
        if end := _date(period.get("end")):
            interval["endDate"] = end
        if len(interval) > 2:
            temporal.append(interval)
    if temporal:
        study_dict["temporalCoverage"] = temporal

    places = [_text(place.get("label")) for place in (population.get("population") or {}).get("Location") or []]
    if places := [place for place in places if place and place != "Unknown"]:
        study_dict["spatialCoverage"] = [{"@type": "Place", "name": place} for place in places]

    if approval_date := _date(study.get("approvalDate")):
        study_dict["datePublished"] = approval_date
    if update_date := _date(study.get("studyUpdateDate")):
        study_dict["dateModified"] = update_date

    # Codebooks describe the dataset's variables; the other documents are what it is based on.
    documents = [document for document in study.get("descriptiveDocuments") or [] if _text(document.get("fileName"))]
    if has_part := [_document(d) for d in documents if _text(d.get("fileType")).casefold() in CODEBOOKS]:
        study_dict["hasPart"] = has_part
    if is_based_on := [_document(d) for d in documents if _text(d.get("fileType")).casefold() not in CODEBOOKS]:
        study_dict["isBasedOn"] = is_based_on

    return study_dict


def build_dataset(dataset_id, study_id, study_dict, dataset):
    url = f"{BASE_URL}/dataset/{dataset_id}"
    output = {
        **study_dict,
        "@type": "Dataset",
        "_id": f"NICHD_DASH_Dataset_{dataset_id}",
        "url": url,
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": CATALOG_NAME,
            "url": f"{BASE_URL}/",
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": url,
        },
        "isPartOf": [
            {
                "@type": "CreativeWork",
                "name": study_dict["name"],
                "identifier": f"NICHD_DASH_Study_{study_id}",
                "url": f"{BASE_URL}/study/{study_id}",
            }
        ],
    }
    distribution = {"@type": "DataDownload", "contentUrl": url}
    if title := _text(dataset.get("datasetTitle")):
        output["name"] = f"{title} in {study_dict['name']}"
    if dataset_description := _text(dataset.get("datasetDescription")):
        study_description = study_dict.get("description")
        output["description"] = (
            f"{dataset_description}\nStudy Description\n{study_description}"
            if study_description
            else dataset_description
        )
    if formats := _texts(dataset.get("datasetFormat")):
        distribution["encodingFormat"] = formats[0] if len(formats) == 1 else formats
    output["distribution"] = distribution
    # DASH gives data only through an approved request, its "Controlled Access", so every
    # dataset is Restricted (Ginger, 2026-12-10).
    output["conditionsOfAccess"] = "Restricted"
    if (status := _text(dataset.get("Status"))) != "Controlled Access":
        logger.warning("Dataset %s has DASH status %r, not Controlled Access", dataset_id, status)
    return output


def parse():
    dataset_studies = get_dataset_studies()
    by_study = {}
    for dataset_id, study_id in dataset_studies.items():
        by_study.setdefault(study_id, []).append(dataset_id)
    logger.info("Found %s datasets in %s studies", len(dataset_studies), len(by_study))
    reuse_publications = get_reuse_publications()

    count = 0
    for study_number, (study_id, dataset_ids) in enumerate(by_study.items(), 1):
        study = _get_json("studyDetails", studyId=study_id)
        if not study or not _text(study.get("Study Name")):
            logger.warning("No details for study %s, skipping its %s datasets", study_id, len(dataset_ids))
            continue
        study_dict = parse_study(study)
        if cited_by := reuse_publications.get(study_id):
            study_dict["citedBy"] = cited_by

        records = []
        for dataset_id in dataset_ids:
            try:
                dataset = _get_json("datasetDetails", datasetId=dataset_id)
            except requests.RequestException as error:
                logger.error("Could not get dataset %s: %s", dataset_id, error)
                continue
            if dataset is None:
                logger.info("No details for dataset %s, skipping", dataset_id)
                continue
            records.append(build_dataset(dataset_id, study_id, study_dict, dataset))

        for record in records:
            related = [
                {
                    "@type": "Dataset",
                    "name": other["name"],
                    "identifier": other["_id"],
                    "hasPart": {"@type": "CreativeWork", "identifier": other["isPartOf"][0]["identifier"]},
                    "includedInDataCatalog": {"@type": "DataCatalog", "name": CATALOG_NAME},
                    "relationship": "Datasets in the same study",
                }
                for other in records
                if other is not record
            ][:MAX_RELATED]
            if related:
                record["isRelatedTo"] = related
            count += 1
            yield record
        logger.info("Study %s of %s (%s): %s datasets", study_number, len(by_study), study_id, len(records))

    logger.info("Finished parsing. Total datasets: %s", count)
    # Raising here discards this crawl's file, and the hub keeps the last one.
    if (missing := len(dataset_studies) - count) > MAX_MISSING * len(dataset_studies):
        raise RuntimeError(f"{missing} of the {len(dataset_studies)} listed datasets gave no record")
