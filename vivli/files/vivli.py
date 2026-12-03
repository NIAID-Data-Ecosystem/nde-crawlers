import datetime
import logging
import re
import time

import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

# for debugging
# import http.client
# http.client.HTTPConnection.debuglevel = 1

# # You must initialize logging, otherwise you'll not see debug output.
# logging.basicConfig()
# logging.getLogger().setLevel(logging.DEBUG)
# requests_log = logging.getLogger("requests.packages.urllib3")
# requests_log.setLevel(logging.DEBUG)
# requests_log.propagate = True

total = 0

# The crawl walks ~8700 studies one request at a time, so a single bad response
# used to discard the whole run -- it died at record 8300 of 8685 on a body that
# was not JSON. `requests` also has no default timeout, which turns a stall into
# an indefinite hang.
REQUEST_TIMEOUT = 120
MAX_RETRIES = 4
RETRY_BACKOFF = 15
# A handful of dud studies is upstream noise; more means something systemic.
MAX_FAILED_STUDIES = 50

# Values Vivli uses for "no value".
PLACEHOLDERS = {"", "na", "n/a", "n/a - amr", "none", "not available", "not applicable"}
# Vivli fills unset dates with .NET's minimum date.
SENTINEL_YEAR = "0001"
# An NIH project number, e.g. R61AT012421-01, 1UG3AR076573-01 or 1OT2HD108112-01.
NIH_GRANT = re.compile(r"[1-9]?([A-Z][0-9A-Z]{2}[A-Z]{2}\d{6})(-\d{2}(?:[A-Z]\d+)*)?")
# Eligibility sexes, as Vivli spells them.
SEXES = {
    "all": ["Female", "Male"],
    "any": ["Female", "Male"],
    "male and female": ["Female", "Male"],
    "male or female": ["Female", "Male"],
    "male": ["Male"],
    "males": ["Male"],
    "female": ["Female"],
    "females": ["Female"],
}
AGE_UNITS = {"year": "years", "month": "months", "week": "weeks", "day": "days", "hour": "hours"}
DAYS_PER_UNIT = {"years": 365.25, "months": 30.4375, "weeks": 7, "days": 1, "hours": 1 / 24}
DATA_USE_AGREEMENT = {
    "@type": "CreativeWork",
    "name": "Vivli Data Use Agreement",
    "url": "https://vivli.org/resources/vivli-data-use-agreement/",
}


def _text(value):
    """`value` stripped, or None when it is not a string or is a placeholder."""
    if not isinstance(value, str):
        return None
    value = " ".join(value.split())
    return None if value.casefold() in PLACEHOLDERS else value


def _texts(values):
    """The real strings in `values`, without repeats, in their first-seen order."""
    return list(dict.fromkeys(text for value in values or [] if (text := _text(value))))


def _date(value):
    """An ISO date from a Vivli timestamp, or None for blanks and the 0001-01-01 sentinel."""
    if not (value := _text(value)) or value.startswith(SENTINEL_YEAR):
        return None
    return datetime.datetime.fromisoformat(value.split(".")[0]).date().isoformat()


def _org_key(name):
    """A funder name without its acronym and punctuation, to spot one funder named twice."""
    name = re.sub(r"\([^)]*\)", "", name).replace("&", "and")
    return re.sub(r"[^a-z0-9]+", " ", name.casefold()).strip()


def _grant_key(grant_id):
    """An NIH project number without its type code and support year, else the id itself."""
    match = NIH_GRANT.fullmatch(grant_id.replace(" ", "").upper())
    return match.group(1) if match else grant_id.replace(" ", "").upper()


def map_research_team(team):
    """The study's research team as authors. Email addresses are left out."""
    authors = []
    for member in team or []:
        given, family = _text(member.get("givenName")), _text(member.get("familyName"))
        if not (name := " ".join(part for part in (given, family) if part)):
            continue
        author = {"@type": "Person", "name": name}
        if given:
            author["givenName"] = given
        if family:
            author["familyName"] = family
        if orcid := _text(member.get("orcidId")):
            author["identifier"] = orcid if orcid.startswith("http") else f"https://orcid.org/{orcid}"
        ror = member.get("rorInformation") or {}
        if affiliation := _text(ror.get("rorName")):
            author["affiliation"] = {"@type": "Organization", "name": affiliation}
            if ror_id := _text(ror.get("rorId")):
                author["affiliation"]["identifier"] = ror_id
        if roles := _texts(role.get("contributorRole") for role in member.get("creditRoles") or []):
            author["role"] = roles
        authors.append(author)
    return authors


def map_funding(request, nih_grants):
    """ROR-identified funders with their grant ids, the older form's funder and grant, sponsors,
    and NIH grants listed as secondary ids. A funder or grant named twice is kept once."""
    funding = []
    ror_funders = set()
    grant_keys = set()
    for organization in request.get("fundingOrganizations") or []:
        if not (name := _text(organization.get("rorName"))):
            continue
        funder = {"@type": "Organization", "name": name}
        if ror_id := _text(organization.get("rorId")):
            funder["identifier"] = ror_id
        if parent := _text(organization.get("parentRorName")):
            funder["parentOrganization"] = parent
        grant = {"@type": "MonetaryGrant", "funder": funder}
        # grantId also holds HEAL Data Platform study pages and "NA".
        if (grant_id := _text(organization.get("grantId"))) and not grant_id.startswith("http"):
            grant["identifier"] = grant_id
            grant_keys.add(_grant_key(grant_id))
        funding.append(grant)
        ror_funders.add(_org_key(name))

    # The funder and grant fields of Vivli's older submission form.
    legacy_funder, legacy_grant = _text(request.get("funder")), _text(request.get("grant"))
    if legacy_grant and _grant_key(legacy_grant) not in grant_keys:
        grant = {"@type": "MonetaryGrant", "identifier": legacy_grant}
        if legacy_funder:
            grant["funder"] = {"@type": "Organization", "name": legacy_funder}
            ror_funders.add(_org_key(legacy_funder))
        funding.append(grant)
        grant_keys.add(_grant_key(legacy_grant))

    sponsors = [request.get("leadSponsor") or {}] + list(request.get("collaborators") or [])
    sponsors.append({"agency": legacy_funder})
    for sponsor in sponsors:
        if (name := _text(sponsor.get("agency"))) and _org_key(name) not in ror_funders:
            funding.append({"@type": "MonetaryGrant", "funder": {"@type": "Organization", "name": name}})
            ror_funders.add(_org_key(name))

    for grant_id in nih_grants:
        if _grant_key(grant_id) not in grant_keys:
            funding.append({"@type": "MonetaryGrant", "identifier": grant_id})
            grant_keys.add(_grant_key(grant_id))
    return funding


def map_sex(value):
    """Eligible sexes as Female/Male; Vivli's "All" means both."""
    if not (value := _text(value)):
        return None
    return SEXES.get(value.casefold(), [value])


def map_age_range(eligibility):
    """The eligible age range as a QuantitativeValue in one unit, or None.

    A range given in two units, as in "1 Month to 17 Years", is converted to years.
    An age of 0 is Vivli's "no limit".
    """
    bounds = {}
    for key, bound in (("minValue", "minimumAge"), ("maxValue", "maximumAge")):
        age = eligibility.get(bound) or {}
        unit = AGE_UNITS.get(str(age.get("timeUnit") or "").casefold().rstrip("s"))
        if isinstance(age.get("ageNum"), (int, float)) and age["ageNum"] > 0 and unit:
            bounds[key] = (age["ageNum"], unit)
    stage = {"@type": "QuantitativeValue"}
    units = {unit for _, unit in bounds.values()}
    for key, (number, unit) in bounds.items():
        if len(units) > 1:
            number = round(number * DAYS_PER_UNIT[unit] / DAYS_PER_UNIT["years"], 2)
        stage[key] = number
    if bounds:
        stage["unitText"] = units.pop() if len(units) == 1 else "years"
    if description := _text(eligibility.get("ageDescription")):
        stage["name"] = description
    return stage if len(stage) > 1 else None


def get_json(session, url, timeout=REQUEST_TIMEOUT, retries=MAX_RETRIES):
    """GET `url` and decode it, retrying transport errors and non-JSON bodies."""
    last_error = None
    for attempt in range(1, retries + 1):
        try:
            response = session.get(url, timeout=timeout)
            response.raise_for_status()
            return response.json()
        except (requests.exceptions.RequestException, ValueError) as error:
            last_error = error
            # A 4xx is about this study, not the connection; retrying it just
            # stalls the crawl behind a record that will never load.
            status = getattr(getattr(error, "response", None), "status_code", None)
            if status is not None and 400 <= status < 500:
                break
            if attempt < retries:
                wait = RETRY_BACKOFF * attempt
                logger.warning(
                    "Attempt %d/%d failed for %s: %s - retrying in %ds", attempt, retries, url, error, wait
                )
                time.sleep(wait)
    raise last_error


def get_ids():
    # we need to create a session to keep-alive the http connection
    # vivli throttles requests (76 seconds!) when starting a new HTTPs connection
    # https://stackoverflow.com/questions/45783655/first-https-request-takes-much-more-time-than-the-rest
    # https://stackoverflow.com/questions/10115126/python-requests-close-http-connection

    with requests.Session() as session:
        url = (
            "https://vivli-prod-cus-srch.search.windows.net/indexes/studies/docs?api-version=2016-09-01&"
            "api-key=C8237BFE70B9CC48489DC7DD84D88379&search=*&$orderby=nctId%20desc,%20sponsorProtocolId%20desc&$count=true"
        )

        request = get_json(session, url)
        global total
        total = request.get("@odata.count")

        while True:
            # for debugging
            # start = time.time()
            # request = session.get(url).json()
            # end = time.time()
            # print('Time: {}. url: {}'.format(end - start, url))

            request = get_json(session, url)
            time.sleep(0.5)
            for value in request["value"]:
                yield value["id"]
            if url := request.get("@odata.nextLink"):
                continue
            else:
                break


def map_study(request):
    """Map one study's /metadata response to an NDE Dataset."""
    output = {
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "Vivli",
            "url": "https://vivli.org/",
            "versionDate": datetime.date.today().isoformat(),
        },
        "@context": "http://schema.org/",
        "@type": "Dataset",
        "_id": "VIVLI_" + request.get("id"),
    }
    amr = request.get("amrDataset") or {}
    antimicrobial = amr.get("antimicrobialContent") or {}

    identifiers = []
    if identifier := request.get("nctId"):
        identifiers.append(identifier)
        output["nctid"] = identifier
    # NIH grant numbers listed as secondary ids are funding, not study ids.
    secondary_ids = _texts(request.get("secondaryIds"))
    nih_grants = [value for value in secondary_ids if NIH_GRANT.fullmatch(value.replace(" ", "").upper())]
    identifiers += [value for value in secondary_ids if value not in nih_grants]

    # A registry named "N/A", or none at all, holds the sponsor protocol id: it is
    # an identifier, but no registry published the metadata.
    sd_publishers = []
    for registry in request.get("registryInfo") or []:
        registry_id = _text(registry.get("registryId"))
        if registry_id:
            identifiers.append(registry_id)
        if name := _text(registry.get("registryName")):
            sd = {"@type": "DataCatalog", "name": name}
            if registry_id:
                sd["identifier"] = registry_id
            sd_publishers.append(sd)
    if sd_publishers:
        output["sdPublisher"] = sd_publishers
    if sponsor_protocol_id := _text(request.get("sponsorProtocolId")):
        identifiers.append(sponsor_protocol_id)
    if identifiers := list(dict.fromkeys(identifier.strip() for identifier in identifiers)):
        output["identifier"] = identifiers

    if acronym := _text(request.get("acronym")):
        output["alternateName"] = acronym

    # principalInvestigator is empty on all but 2 of ~8,800 studies; the
    # research team (Vivli 4.x) names the people, with ORCID iDs and CRediT roles.
    if author := _text(request.get("orgName")):
        output["author"] = {"@type": "Organization", "name": author}
    if research_team := map_research_team(request.get("researchTeam")):
        output["author"] = [output["author"], *research_team] if output.get("author") else research_team

    if name := request.get("studyTitle"):
        output["name"] = "Dataset from " + name

    if funding := map_funding(request, nih_grants):
        output["funding"] = funding

    temporal_coverage = {"@type": "TemporalInterval"}
    if start_date := _date(request.get("studyStartDate")) or _date(request.get("startDate")):
        temporal_coverage["startDate"] = start_date
    if end_date := _date(request.get("actualStudyCompletionDate")) or _date(request.get("endDate")):
        temporal_coverage["endDate"] = end_date
    # AMR surveillance datasets give only the years their isolates were collected.
    if len(temporal_coverage) == 1 and (years := sorted(_texts(amr.get("yearsDataCollected")))):
        temporal_coverage.update(startDate=years[0], endDate=years[-1])
    if len(temporal_coverage) > 1:  # More than just @type
        output["temporalCoverage"] = temporal_coverage

    spatial_coverage = []
    for location in request.get("locationsOfStudySites") or amr.get("countries") or []:
        sc = {"@type": "AdministrativeArea", "administrativeType": "country"}
        if name := _text(location.get("name")):
            sc["name"] = name
        if identifier := _text(location.get("code")):
            sc["identifier"] = identifier
        if len(sc) > 2:
            spatial_coverage.append(sc)
    if spatial_coverage:
        output["spatialCoverage"] = spatial_coverage

    keywords = [request.get("phase"), request.get("studyType")]
    keywords += request.get("interventionNames") or []
    keywords += [item.get("term") for item in request.get("populationVocabularyItems") or []]
    keywords += [item.get("term") for item in request.get("interventionVocabularyItems") or []]
    keywords += request.get("therapeuticAreas") or []
    keywords += antimicrobial.get("antimicrobials") or []
    if keywords := _texts(keywords):
        output["keywords"] = keywords

    if conditions := _texts(request.get("conditions")) or _texts(request.get("extractedConditions")):
        output["healthCondition"] = [{"@type": "DefinedTerm", "name": condition} for condition in conditions]

    if organisms := _texts(antimicrobial.get("organisms")):
        output["infectiousAgent"] = [{"@type": "DefinedTerm", "name": organism} for organism in organisms]

    sample = {"@type": "Sample"}
    if amr:
        # The records of an AMR surveillance dataset are isolates, not enrolled subjects.
        if (isolates := amr.get("numberOfIsolates")) and isolates > 0:
            sample["sampleQuantity"] = {"@type": "QuantitativeValue", "value": isolates, "unitText": "isolates"}
    else:
        sample["sampleType"] = {
            "@type": "DefinedTerm",
            "name": "Study Subject",
            "url": "http://purl.obolibrary.org/obo/NCIT_C41189",
            "inDefinedTermSet": "NCIT",
            "termCode": "NCIT_C41189",
        }
        # 0 is Vivli's unreported enrollment.
        if (actual_enrollment := request.get("actualEnrollment")) and actual_enrollment > 0:
            sample["sampleQuantity"] = {
                "@type": "QuantitativeValue",
                "value": actual_enrollment,
                "unitText": "enrolled subjects",
                "unitCode": "http://purl.obolibrary.org/obo/NCIT_C207572",
            }
    if participant_eligibility := request.get("participantEligibility"):
        if sexes := map_sex(participant_eligibility.get("sex")):
            sample["sex"] = sexes
        if developmental_stage := map_age_range(participant_eligibility):
            sample["developmentalStage"] = developmental_stage
    if len(sample) > 1:
        output["sample"] = sample

    # outcomeNames is a list with one domain per outcome, so names repeat
    vm_names = list(request.get("outcomeNames") or [])
    for outcome in request.get("outcomes") or []:
        vm_names.append(outcome.get("specificMeasurement"))
    vm_names = dict.fromkeys(name.strip() for name in vm_names if name and name.strip())

    if vm_names:
        output["variableMeasured"] = [{"@type": "DefinedTerm", "name": name} for name in vm_names]

    # The DOI comes as a URL; NDE keeps the bare DOI and links the URL.
    if doi_url := _text(request.get("digitalObjectId")) or _text(request.get("studyMetadataDoi")):
        output["doi"] = re.sub(r"^https?://(dx\.)?doi\.org/", "", doi_url, flags=re.IGNORECASE)
        output["url"] = doi_url
        output["includedInDataCatalog"]["archivedAt"] = doi_url

    # The same study at its host repository (YODA, BioLINCC, DASH ...), and its
    # sponsor's study register page.
    if same_as := _text(request.get("externalStudyUri")):
        output["sameAs"] = same_as
    if register_page := _text(request.get("alternativeMetadataDocumentUri")):
        output["mainEntityOfPage"] = register_page
    related = [
        {"@type": "CreativeWork", "name": _text(link.get("title")), "url": url}
        for link in request.get("externalLinks") or []
        if (url := _text(link.get("uri")))
    ]
    if related := [{key: value for key, value in link.items() if value} for link in related]:
        output["isRelatedTo"] = related

    if description := request.get("description"):
        output["description"] = description
    elif description := request.get("extractedBriefSummary"):
        output["description"] = description
    elif description := _text(amr.get("protocolSummary")) or _text(amr.get("primaryObjective")):
        output["description"] = description

    for field, keys in (
        ("dateCreated", ("draftCreatedDate", "createdDate", "submittedDate")),
        ("datePublished", ("postedDate",)),
        ("dateModified", ("updatedDate",)),
    ):
        if date := next(filter(None, (_date(request.get(key)) for key in keys)), None):
            output[field] = date

    # set conditionsOfAccess and isAccessibleForFree
    output["conditionsOfAccess"] = "Restricted"
    output["isAccessibleForFree"] = True
    # Data requests go through Vivli's data use agreement; AMR data through amr.vivli.org.
    if not amr:
        output["usageInfo"] = dict(DATA_USE_AGREEMENT)

    return output


def parse():
    # mapping https://docs.google.com/spreadsheets/d/1c7Iv2PrZPfs_QXIu5IWQfLKp0hc0HGK0Kl5Vqd9Dcpw/edit#gid=0
    ids = get_ids()
    with requests.Session() as session:
        logger.info("Getting IDS...")
        count = 0
        failed = []
        for _id in ids:
            url = "https://prod-api.vivli.org/api/studies/" + _id + "/metadata"
            try:
                request = get_json(session, url)
            except (requests.exceptions.RequestException, ValueError) as error:
                # One unreadable study out of thousands must not discard the
                # crawl, but a systemic break still has to fail loudly.
                logger.error("Skipping study %s: %s", _id, error)
                failed.append(_id)
                if len(failed) > MAX_FAILED_STUDIES:
                    raise RuntimeError(
                        f"Stopping after {len(failed)} unreadable studies (limit {MAX_FAILED_STUDIES}); "
                        f"most recent: {failed[-10:]}"
                    ) from error
                continue
            # pprint(request)
            time.sleep(0.5)

            count += 1
            if count % 100 == 0:
                logger.info("Number of Records Parsed: %s", count)

            yield map_study(request)

        if count == total:
            logger.info("Total number of documents parsed: %s", count)
        else:
            logger.warning(
                "Did not parse all the records \n" "Total number parsed: %s \n Total number of documents: %s",
                count,
                total,
            )
