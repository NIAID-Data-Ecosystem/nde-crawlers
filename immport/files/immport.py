import logging
import re
import time

import requests

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s", level=logging.INFO, datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger("nde-logger")

CATALOG_NAME = "Immunology Database and Analysis Portal (ImmPort)"
STUDY_URL = "https://immport.org/shared/study/{}"
USER_AGREEMENT_URL = "https://www.immport.org/agreement"
USER_AGREEMENT = {
    "@type": "CreativeWork",
    "name": "User Agreement for the NIAID Immunology Database and Analysis Portal (ImmPort)",
    "url": USER_AGREEMENT_URL,
}

# Search field values that say nothing about the study.
PLACEHOLDERS = {"other", "unknown", "not specified", "not applicable", "not provided", "no research focus specified"}
# The search API's unit for minimum_age and maximum_age.
AGE_UNITS = {"Years": "years", "Months": "months", "Weeks": "weeks", "Days": "days", "Hours": "hours"}
DATE = re.compile(r"\d{4}-\d{2}-\d{2}")
HTML_TAG = re.compile(r"</?[a-zA-Z][^>]*>")
NCT_ID = re.compile(r"NCT\d{8}", re.IGNORECASE)
# Search list values end in a count, as in "CD4 (8033)" or "SDY557 (230)".
COUNTED = re.compile(r"^(.*?)\s*\((\d+)\)$")

REQUEST_TIMEOUT = 30
REQUEST_ATTEMPTS = 5
TRANSIENT_ERRORS = (
    requests.exceptions.Timeout,
    requests.exceptions.ConnectionError,
    requests.exceptions.ChunkedEncodingError,
)


def get_json(url, **kwargs):
    """GET `url` as JSON, retrying TRANSIENT_ERRORS. Re-raises the last one after REQUEST_ATTEMPTS tries."""
    for attempt in range(1, REQUEST_ATTEMPTS + 1):
        try:
            return requests.get(url, timeout=REQUEST_TIMEOUT, **kwargs).json()
        except TRANSIENT_ERRORS as e:
            logger.info(f"{type(e).__name__} fetching {url} (attempt {attempt}/{REQUEST_ATTEMPTS})")
            if attempt == REQUEST_ATTEMPTS:
                raise
            time.sleep(5 * attempt)


def get_studies():
    """Return {study accession: study search hit} for every ImmPort study.

    The search hit reports fields the JSON-LD export leaves out, such as
    actual_enrollment. A search page that keeps failing fails the crawl
    instead of leaving its studies out.
    """
    base_url = "https://www.immport.org/shared/data/query/api/search/study?term="
    page_size = 500
    from_record = 0
    studies = {}
    while True:
        immport_search_payload = {"pageSize": page_size, "fromRecord": from_record, "sortFieldDirection": "desc"}
        j = get_json(base_url, params=immport_search_payload)
        studies.update((h["_id"], h.get("_source", {})) for h in j["hits"]["hits"])

        from_record += page_size
        time.sleep(1)
        logger.info(f"Retrieved ids: {len(studies)}")
        if len(j["hits"]["hits"]) < page_size:
            break
    return studies


def _unique(values):
    """`values` without repeats, compared case-insensitively, in their first-seen order."""
    seen = {}
    for value in values:
        seen.setdefault(value.casefold(), value)
    return list(seen.values())


def _search_values(study, field):
    """A search field's values, a list or one string, without blanks and placeholders."""
    values = study.get(field)
    values = [" ".join(v.split()) for v in (values if isinstance(values, list) else [values]) if isinstance(v, str)]
    return [value for value in values if value and value.casefold() not in PLACEHOLDERS]


def _uncounted(value):
    """Drop a search value's trailing count: "CD4 (8033)" → "CD4"."""
    match = COUNTED.match(value)
    return match.group(1) if match else value


def _type_terms(schema_json, field):
    """Type an ontology term list ImmPort exports untyped, and its `curatedBy`."""
    terms = schema_json.get(field)
    if not terms:
        return
    for term in terms if isinstance(terms, list) else [terms]:
        if not isinstance(term, dict):
            continue
        term.setdefault("@type", "DefinedTerm")
        # "ImmPort Curation" is a curation effort by the repository, not a tool.
        if isinstance(term.get("curatedBy"), dict):
            term["curatedBy"].setdefault("@type", "Organization")


def map_schema_json(schema_json):
    """Map the ImmPort JSON-LD export to the NDE schema.

    The JSON-LD export is already largely schema.org compatible.
    This function handles the remaining transformations:
    - Remove JSON-LD context fields
    - includedInDataCatalog: use the curated ImmPort catalog name
    - creator → author (with affiliation wrapping)
    - citation → citedBy
    - species/measurementTechnique: wrap strings in {"name": ...}
    - keywords: drop HTML objectives and repeats
    - license (ImmPort's user agreement) → also usageInfo
    """
    # Remove JSON-LD context fields not needed downstream
    schema_json.pop("@context", None)
    schema_json.pop("@id", None)

    # The export labels ImmPort's own catalog with its tagline ("ImmPort -
    # Bioinformatics For the Future of Immunology"); NDE searches by the curated name.
    catalogs = schema_json.get("includedInDataCatalog")
    for catalog in catalogs if isinstance(catalogs, list) else [catalogs]:
        if isinstance(catalog, dict) and "immport" in str(catalog.get("name", "")).casefold():
            catalog["name"] = CATALOG_NAME

    # creator → author (wrap affiliation string in {"name": ...})
    if author := schema_json.pop("creator", None):
        for data in author:
            if isinstance(data.get("affiliation"), str):
                data["affiliation"] = {"@type": "Organization", "name": data["affiliation"]}
            # The upstream JSON-LD does not always type its creators.
            data.setdefault("@type", "Person")
        schema_json["author"] = author

    # citation → citedBy
    if cited_by := schema_json.pop("citation", None):
        schema_json["citedBy"] = cited_by

    # species: list of strings → list of {"name": ...}
    if species := schema_json.pop("species", None):
        if isinstance(species, list):
            species_list = [{"@type": "DefinedTerm", "name": s} for s in species]
            if species_list:
                schema_json["species"] = species_list
        else:
            schema_json["species"] = {"@type": "DefinedTerm", "name": species}

    # measurementTechnique: list of strings → list of {"name": ...}
    if measurement_techniques := schema_json.pop("measurementTechnique", None):
        mt_list = [{"@type": "DefinedTerm", "name": mt} for mt in measurement_techniques]
        if mt_list:
            schema_json["measurementTechnique"] = mt_list

    # healthCondition comes through from the JSON-LD export untouched, and
    # ImmPort types neither the term nor the curation record on it.
    _type_terms(schema_json, "healthCondition")

    # Some studies export their objectives, as HTML, as a keyword, and keywords repeat.
    if keywords := schema_json.pop("keywords", None):
        keywords = [k.strip() for k in (keywords if isinstance(keywords, list) else [keywords]) if isinstance(k, str)]
        if keywords := _unique(k for k in keywords if k and not HTML_TAG.search(k)):
            schema_json["keywords"] = keywords

    # The license ImmPort exports is its user agreement, which governs data use.
    license_url = re.sub(r"^https?://(www\.)?", "", str(schema_json.get("license", ""))).rstrip("/").casefold()
    if license_url == "immport.org/agreement":
        schema_json["usageInfo"] = dict(USER_AGREEMENT)

    # identifier: list of strings/dicts → list of strings (extract "value" if dict)
    if identifiers := schema_json.pop("identifier", None):
        id_list = []
        for identifier in identifiers:
            if isinstance(identifier, dict) and "value" in identifier:
                id_list.append(identifier["value"])
            elif isinstance(identifier, str):
                id_list.append(identifier)
        if id_list:
            schema_json["identifier"] = id_list

    schema_json["conditionsOfAccess"] = "Closed"

    return schema_json


def map_grants(schema_json, grant_titles):
    """Name each grant after its title, which the JSON-LD export gives as the funder's name.

    A grant NIH RePORTER knows is replaced by its curated record at upload, but
    any other grant would list its title as the funder. The funder itself is not
    in the export. ImmPort's own NIAID funding entry, which has no grant
    identifier, keeps its funder.
    """
    for grant in schema_json.get("funding") or []:
        if not isinstance(grant, dict):
            continue
        grant.setdefault("@type", "MonetaryGrant")
        if not grant.get("identifier") or not isinstance(grant.get("funder"), dict):
            continue
        funder = grant["funder"]
        title = str(funder.get("name") or "").strip()
        if title and title not in grant_titles:
            continue
        del grant["funder"]
        if title:
            grant["name"] = title
        # Some grants list two RePORTER pages, comma-separated.
        if url := str(funder.get("url") or "").split(",")[0].strip():
            grant["url"] = url


def map_study_pi(study):
    """The study PIs ("Name: Affiliation") as authors, for studies whose JSON-LD has no creator."""
    authors = []
    for pi in _unique(_search_values(study, "study_pi")):
        name, _, affiliation = pi.partition(":")
        author = {"@type": "Person", "name": name.strip()}
        # ImmPort prefixes an affiliation it has no organization record for with "Other: ".
        affiliation = affiliation.strip().removeprefix("Other:").strip()
        if affiliation:
            author["affiliation"] = {"@type": "Organization", "name": affiliation}
        if author["name"]:
            authors.append(author)
    return authors


def _age(value):
    """A minimum_age or maximum_age ("  18.00", "    .00", "Not Applicable") as a number, or None."""
    try:
        age = float(str(value).strip())
    except ValueError:
        return None
    if age < 0:  # -9 marks an unknown age
        return None
    return int(age) if age.is_integer() else age


def map_age_range(study):
    """The study's eligible age range, in its own unit, as a QuantitativeValue.

    min_age and max_age are not used: they hold the same range converted to
    years, so a mouse study's "10 to 20 weeks" reads 0.19 to 0.38 there.
    """
    if not (unit := AGE_UNITS.get(study.get("age_unit"))):
        return None
    low, high = _age(study.get("minimum_age")), _age(study.get("maximum_age"))
    # 0 to 0, or no ages at all, is an unrecorded range.
    if not high and not low:
        return None
    if low is not None and high is not None and low > high:
        return None
    age_range = {"@type": "QuantitativeValue", "unitText": unit}
    if low is not None:
        age_range["minValue"] = low
    if high:
        age_range["maxValue"] = high
    return age_range


def map_study_search(study):
    """Map the study search fields the JSON-LD export leaves out."""
    search_dict = {}

    sample = {"@type": "Sample"}
    # 0 marks unreported enrollment, as on the CITC consortium study (SDY1432).
    if actual_enrollment := study.get("actual_enrollment"):
        sample["sampleQuantity"] = {
            "@type": "QuantitativeValue",
            "value": actual_enrollment,
            "unitText": "enrolled subjects",
            "unitCode": "http://purl.obolibrary.org/obo/NCIT_C207572",
        }
    if sexes := _search_values(study, "gender"):
        sample["sex"] = sorted(_unique(sexes))
    if sample_types := _search_values(study, "biosample_type"):
        sample["sampleType"] = [{"@type": "DefinedTerm", "name": name} for name in _unique(sample_types)]
    if age_range := map_age_range(study):
        sample["developmentalStage"] = age_range
    if len(sample) > 1:
        search_dict["sample"] = sample

    # ImmPort's first and latest data releases of the study.
    for field, date_field in (
        ("initial_data_release_date", "datePublished"),
        ("latest_data_release_date", "dateModified"),
    ):
        if DATE.fullmatch(released := str(study.get(field))):
            search_dict[date_field] = released

    links = _search_values(study, "clinicaltrials_link")
    if nctids := _unique(nctid.upper() for link in links for nctid in NCT_ID.findall(link)):
        search_dict["nctid"] = nctids

    # The analytes and lab test panels the study measured. A panel repeated per
    # visit is numbered ("Chloride Measurement_3"). Assessment panels are left
    # out: most are form names or per-subject panel IDs, not variables.
    variables = [_uncounted(value) for value in _search_values(study, "analyte_preferred_count")]
    variables += [re.sub(r"_\d+$", "", _uncounted(value)) for value in _search_values(study, "lab_test_panel_count")]
    if variables := _unique(v for v in variables if v):
        search_dict["variableMeasured"] = [{"@type": "DefinedTerm", "name": name} for name in variables]

    if research_focus := _search_values(study, "research_focus"):
        search_dict["keywords"] = research_focus

    # Other studies that share subjects with this one, as "SDY557 (230)".
    related = _unique(_uncounted(value) for value in _search_values(study, "shared_subject_count"))
    if related := [accession for accession in related if re.fullmatch(r"SDY\d+", accession)]:
        search_dict["isRelatedTo"] = [
            {"@type": "Dataset", "identifier": accession, "url": STUDY_URL.format(accession)} for accession in related
        ]

    return search_dict


def merge_study_search(schema_json, study):
    """Add the search hit's fields to a mapped JSON-LD record."""
    map_grants(schema_json, {title.strip() for title in study.get("contract_grant_name") or []})

    search_dict = map_study_search(study)
    if research_focus := search_dict.pop("keywords", None):
        schema_json["keywords"] = _unique(schema_json.get("keywords", []) + research_focus)
    schema_json.update(search_dict)

    if not schema_json.get("author") and (authors := map_study_pi(study)):
        schema_json["author"] = authors
    return schema_json


def map_protocol_json(protocol_json, immport_id):
    protocol_dict = {}
    if protocols := protocol_json.get("protocols"):
        is_based_on_list = []
        for protocol in protocols:
            is_based_on_dict = {"@type": "CreativeWork"}
            if description := protocol.get("description"):
                is_based_on_dict["description"] = description
            if file_name := protocol.get("fileName"):
                is_based_on_dict["name"] = file_name
            if name := protocol.get("name"):
                is_based_on_dict["name"] = name
            if original_file_name := protocol.get("originalFileName"):
                is_based_on_dict["name"] = original_file_name
            if protocol_accession := protocol.get("protocolAccession"):
                is_based_on_dict["identifier"] = protocol_accession
            if protocol_type := protocol.get("type"):
                is_based_on_dict["additionalType"] = {"name": protocol_type}
            if bool(is_based_on_dict):
                is_based_on_dict["url"] = f"https://www.immport.org/browser/?path={immport_id}"
                is_based_on_list.append(is_based_on_dict)
        if len(is_based_on_list):
            protocol_dict["isBasedOn"] = is_based_on_list
    return protocol_dict


def parse():
    studies = get_studies()

    count = 0

    for immport_id, study in studies.items():
        count += 1
        logger.info(f"Processing ImmPort ID: {immport_id} ({count}/{len(studies)})")

        schema_url = f"https://s3.immport.org/release/metadata/Study_{immport_id}"
        try:
            schema_json = get_json(schema_url)
            schema_json = map_schema_json(schema_json)
        except TRANSIENT_ERRORS as e:
            logger.info(f"Skipping {immport_id}, could not fetch its JSON-LD: {e}")
            continue

        merge_study_search(schema_json, study)

        protocol_url = f"https://www.immport.org/shared/data/query/ui/study/design/{immport_id}"
        try:
            protocol_json = get_json(protocol_url)
            protocol_json = map_protocol_json(protocol_json, immport_id)
        except TRANSIENT_ERRORS as e:
            logger.info(f"Could not fetch ImmPort protocols for {immport_id}: {e}")
            protocol_json = {}

        if protocol_json:
            schema_json.update(protocol_json)

        yield schema_json
