import logging
import re
from datetime import datetime

import dateutil.parser
import requests
import validators

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")


# Strip a trailing all-uppercase abbreviation in parens (e.g. "Tuberculosis (TB)"
# -> "Tuberculosis"). Limited to 2-7 char uppercase tokens so we don't accidentally
# strip mixed-case parentheticals like "(SARS-CoV-2)" or full alt-name annotations.
_TRAILING_UPPER_ABBR = re.compile(r"\s*\(([A-Z][A-Z0-9]{1,6})\)\s*$")

# The pmid inside a PubMed article URL.
_PUBMED_PMID = re.compile(r"pubmed\.ncbi\.nlm\.nih\.gov/(\d+)")
# A full DOI, registrant prefix included. The citations stage looks the DOI up
# verbatim, so the "10.xxxx/" prefix has to survive.
_DOI = re.compile(r"10\.\d{4,9}/[^\s\"'<>]+")
# The version suffix of a bioRxiv / medRxiv URL ("10.1101/2023.12.13.571479v1").
_PREPRINT_VERSION = re.compile(r"^(10\.1101/.+?)v\d+$")

# Two parse defaults that differ in year, month and day: a part dateutil took from the default
# comes out different between the two parses.
_DATE_DEFAULTS = (datetime(2000, 1, 1), datetime(2001, 2, 2))

# An ISO date at year, month or day precision, with an optional time part.
_ISO_DATE = re.compile(r"(\d{4}(?:-\d{2}){0,2})(?:T.*)?")

# grant_information: "<grant title> (<grant number>)".
_GRANT = re.compile(r"(?P<name>.*?)\s*\((?P<identifier>[^()]*\d[^()]*)\)")

_CATALOG_URL = "https://accessclinicaldata.niaid.nih.gov/"

_ACTT_STUDY = {
    "name": "Adaptive COVID-19 Treatment Trial",
    "identifier": "ACTT",
    "url": "https://www.nih.gov/news-events/news-releases/fourth-iteration-covid-19-treatment-trial-underway",
}
# The four ACTT iterations are separate studies in the API that cross-reference
# each other. Keyed by nct number; the value is the dataset name a sibling uses
# when pointing at it.
_ACTT_ITERATIONS = {
    "NCT04280705": "Adaptive COVID-19 Treatment Trial (ACTT-1) - Dataset update released August 2021",
    "NCT04401579": "Adaptive COVID-19 Treatment Trial 2 (ACTT-2) - Dataset update released October 2021",
    "NCT04492475": "Adaptive COVID-19 Treatment Trial 3 (ACTT-3) - New dataset released October 2021",
    "NCT04640168": "Adaptive COVID-19 Treatment Trial 4 (ACTT-4) - New dataset released May 2022",
}
_ACTT_RELATIONSHIP = "Different iteration of the same study, the Adaptive COVID-19 Treatment Trial"


def _clean_health_condition_name(value):
    if not isinstance(value, str):
        return value
    m = _TRAILING_UPPER_ABBR.search(value)
    if m:
        return value[: m.start()].strip()
    return value


def _to_iso_date(value):
    """An API date as YYYY-MM-DD, YYYY-MM or YYYY, at the precision the API gave, or None.

    The API mixes full ISO timestamps with month-precision names ("December
    2025") and the placeholder "Coming Soon". An unparseable value is logged and
    dropped, so one odd date cannot take down the whole crawl.
    """
    if not value or value == "Coming Soon":
        return None
    try:
        first, second = (dateutil.parser.parse(str(value), ignoretz=True, default=d) for d in _DATE_DEFAULTS)
    except (dateutil.parser.ParserError, OverflowError, TypeError, ValueError):
        logger.warning("Could not parse date: %r", value)
        return None
    if first.year != second.year:
        logger.warning("Date without a year: %r", value)
        return None
    if first.month != second.month:
        return f"{first.year:04d}"
    if first.day != second.day:
        return f"{first.year:04d}-{first.month:02d}"
    return first.date().isoformat()


def _to_partial_iso_date(value):
    """The date part of an ISO date or timestamp, at its own precision ("2019", "2019-05", "2019-05-01"), or None."""
    value = str(value or "").strip()
    if not value:
        return None
    if match := _ISO_DATE.fullmatch(value):
        try:
            dateutil.parser.isoparse(match.group(1))
            return match.group(1)
        except ValueError:
            pass
    logger.warning("Not an ISO date: %r", value)
    return None


def _temporal_coverage(study):
    """The study's start and completion dates as a TemporalInterval, or None."""
    interval = {}
    if start := _to_partial_iso_date(study.get("study_start_date")):
        interval["startDate"] = start
    if end := _to_partial_iso_date(study.get("study_completion_date")):
        interval["endDate"] = end
    if not interval:
        return None
    return {"@type": "TemporalInterval", "temporalType": "study date", **interval}


def _grant(grant_information):
    """A MonetaryGrant from grant_information, or None."""
    text = (grant_information or "").strip()
    if not text:
        return None
    if match := _GRANT.fullmatch(text):
        grant = {"@type": "MonetaryGrant", "identifier": match["identifier"].strip()}
        if name := match["name"].strip():
            grant["name"] = name
        return grant
    return {"@type": "MonetaryGrant", "name": text}


def _actt_links(nct_number):
    """The curated isPartOf / isRelatedTo links between the four ACTT iterations."""
    if nct_number not in _ACTT_ITERATIONS:
        return {}
    return {
        "isPartOf": [{"@type": "CreativeWork", **_ACTT_STUDY}],
        "isRelatedTo": [
            {
                "@type": "Dataset",
                "name": name,
                "identifier": "accessclinicaldata_" + nct,
                "hasPart": {"@type": "CreativeWork", "identifier": "ACTT"},
                "includedInDataCatalog": {"@type": "DataCatalog", "name": "accessclinicaldata@NIAID (ACD@NIAID)"},
                "relationship": _ACTT_RELATIONSHIP,
            }
            for nct, name in _ACTT_ITERATIONS.items()
            if nct != nct_number
        ],
    }


def parse():
    url = "https://accessclinicaldata.niaid.nih.gov/api/studies"
    response = requests.get(url)
    studies = response.json()
    count = 0

    for study in studies:
        result = {}

        nct_number = study.get("nct_number")
        result.update(_actt_links(nct_number))

        result["name"] = study.get("title")
        brief_title = (study.get("brief_title") or "").strip()
        if brief_title and brief_title != (result["name"] or "").strip():
            result["alternateName"] = brief_title
        unique_id = study.get("cmc_unique_id")
        result["description"] = study.get("description")
        result["abstract"] = study.get("brief_study_description")
        result["usageInfo"] = {
            "@type": "CreativeWork",
            "url": "https://accessclinicaldata.niaid.nih.gov/api/files/NIAIDDUAAccessclinicaldata@NIAID.pdf",
        }

        has_part_list = []
        for doc in study.get("study_documents", []):
            s3_location = doc.get("s3_location")
            if s3_location is None or s3_location.endswith(".zip"):
                continue

            creative_work = {
                "@type": "CreativeWork",
                "name": doc.get("file_name"),
                "url": "https://accessclinicaldata.niaid.nih.gov/api/files/" + s3_location
            }
            if data_format := doc.get("data_format"):
                creative_work["encodingFormat"] = data_format

            has_part_list.append(creative_work)

        if has_part_list:
            result["hasPart"] = has_part_list

        result["datePublished"] = _to_iso_date(study.get("data_availability_date"))
        # most_recent_update first: ACTT and ACTT-2 carry both, and they differ.
        result["dateModified"] = _to_iso_date(
            study.get("most_recent_update") or study.get("most_recent_update_datetime")
        )
        result["temporalCoverage"] = _temporal_coverage(study)

        result["additionalType"] = study.get("data_available")
        funding = []
        if creator := study.get("creator"):
            funding.append({"@type": "MonetaryGrant", "funder": {"@type": "Organization", "name": creator}})
        if grant := _grant(study.get("grant_information")):
            funding.append(grant)
        result["funding"] = funding
        if nct_number and nct_number != "N/A":
            result["nctid"] = nct_number
        if condition := study.get("condition"):
            result["healthCondition"] = {"@type": "DefinedTerm", "name": _clean_health_condition_name(condition)}
        # ACD's study type ("Interventional", "Observational", ...) as given. The measurement_technique
        # stage maps it once "mt mappings" has an acd_niaid_new tab.
        if category := (study.get("category") or "").strip():
            result["measurementTechnique"] = [{"@type": "DefinedTerm", "name": category}]
        result["mainEntityOfPage"] = study.get("clinical_trial_website")

        citation_url = study.get("publications")
        if citation_url and validators.url(citation_url):
            if pmid_match := _PUBMED_PMID.search(citation_url):
                result["pmids"] = pmid_match.group(1)
            elif doi_match := _DOI.search(citation_url):
                doi = _PREPRINT_VERSION.sub(r"\1", doi_match.group())
                result["citation"] = [{"@type": "ScholarlyArticle", "doi": doi, "url": citation_url}]
            else:
                result["citation"] = [{"@type": "ScholarlyArticle", "url": citation_url}]

        result["conditionsOfAccess"] = "Restricted" if study.get("data_available_for_request") else "Closed"

        # nct_number arrives as "", None or "N/A" when the study has no trial
        # registration; none of those belong in identifier.
        identifiers = []
        for value in (unique_id, nct_number):
            if value and value.strip().upper() != "N/A" and value not in identifiers:
                identifiers.append(value)
        if not identifiers:
            logger.warning("Skipping study with no usable identifier: %r", study.get("title"))
            continue
        result["identifier"] = identifiers

        primary_id = identifiers[0]
        result["_id"] = "accessclinicaldata_" + primary_id.lower()
        dataset_url = "https://accessclinicaldata.niaid.nih.gov/study-viewer/clinical_trials/" + primary_id
        result["url"] = dataset_url
        result["includedInDataCatalog"] = {
            "@type": "DataCatalog",
            "name": "accessclinicaldata@NIAID (ACD@NIAID)",
            "url": _CATALOG_URL,
            "archivedAt": dataset_url,
        }
        result["@type"] = "Dataset"

        # Drop keys the API left empty. "" is as useless to Elasticsearch as None,
        # and both show up here (clinical_trial_website, most notably).
        clean_result = {k: v for k, v in result.items() if v not in (None, "", [], {})}

        yield clean_result

        count += 1
        logger.info("Parsed %s records", count)

    logger.info("Finished Parsing. Total Records: %s", count)
    assert count < 10000, "Records have reached 10000, check API if records exceed 10000."
