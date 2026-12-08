import datetime
import html
import logging
import re

import requests
from api_secret import QIITA_EMAIL, QIITA_PASSWORD

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

BASE_URL = "https://qiita.ucsd.edu"
ENA_URL = "https://www.ebi.ac.uk/ena/browser/view/{}"
# Qiita's documented no-login downloads of a public study's data.
BIOM_DOWNLOAD_URL = f"{BASE_URL}/public_download/?data=biom&study_id={{}}"
SAMPLE_INFO_DOWNLOAD_URL = f"{BASE_URL}/public_download/?data=sample_information&study_id={{}}"

# The listing's HTML fields (pubs, pi) are anchors around the value.
LINK_TEXT = re.compile(r"<a\b[^>]*>(.*?)</a>", re.IGNORECASE | re.DOTALL)
# Owners enter DOIs freely: "doi: 10.1/x", "doi.org/10.1/x", two joined by ";".
DOI = re.compile(r"10\.\d{4,9}/[^\s;,]+")
PMID = re.compile(r"\d{1,9}")
PMCID = re.compile(r"PMC\d+", re.IGNORECASE)

# The sample-information columns used for species, places, dates and the sample aggregate.
SAMPLE_COLUMNS = (
    "host_scientific_name",
    "geo_loc_name",
    "country",
    "collection_timestamp",
    "sample_type",
    "host_body_site",
    "host_sex",
    "sex",
)
# Qiita's (EBI's) missing-value terms; Qiita returns an unset value as "None".
SAMPLE_PLACEHOLDERS = {
    "",
    "not applicable",
    "not provided",
    "not collected",
    "missing",
    "unknown",
    "not determined",
    "restricted access",
    "none",
    "na",
    "n/a",
}
# Blanks and other controls are not samples of the study.
CONTROL_SAMPLE = re.compile(r"\bblank\b|\bcontrol\b|\bmock\b", re.IGNORECASE)
SEXES = {"female": "Female", "male": "Male"}
# Multi-site studies list many places and sample types; keep a record readable.
MAX_SAMPLE_TERMS = 50


def get_public_study_url(study_id):
    return f"{BASE_URL}/public/?study_id={study_id}"


def get_authenticated_session():
    """Login to Qiita and return an authenticated requests session."""
    session = requests.Session()

    response = session.post(
        f"{BASE_URL}/auth/login/",
        data={
            "username": QIITA_EMAIL,
            "password": QIITA_PASSWORD,
        },
        headers={
            "Referer": f"{BASE_URL}/auth/login/",
            "Origin": BASE_URL,
        },
    )

    if "user" not in session.cookies:
        raise RuntimeError("Failed to authenticate with Qiita — check credentials in api_secret.py")

    logger.info("Successfully authenticated with Qiita")
    return session


session = get_authenticated_session()


def retrieve_study_metadata():
    logger.info("Retrieving study metadata from Qiita")

    url = f"{BASE_URL}/study/list_studies/?&user={QIITA_EMAIL}&visibility=public&sEcho=344&query=&_=1665437236850"
    r = session.get(url)
    return r.json()["aaData"]


def retrieve_study_samples(study_id):
    """The study's sample information for SAMPLE_COLUMNS, as {column: [one value per sample]}.

    One request lists the study's columns, then one per wanted column it has.
    The no-login sample-information download holds every column and can be
    hundreds of MB (American Gut), so it is not used.
    """
    url = f"{BASE_URL}/study/description/sample_template/columns/"
    response = session.get(url, params={"study_id": study_id}, timeout=120)
    response.raise_for_status()
    columns = set(response.json().get("values") or [])
    samples = {}
    for column in SAMPLE_COLUMNS:
        if column in columns:
            response = session.get(url, params={"study_id": study_id, "column": column}, timeout=300)
            response.raise_for_status()
            samples[column] = response.json().get("values") or []
    return samples


def _sample_values(samples, *columns):
    """The distinct real values of the first of `columns` a study has, without placeholders."""
    for column in columns:
        if values := samples.get(column):
            cleaned = (" ".join(str(value).split()) for value in values if value is not None)
            return list(dict.fromkeys(value for value in cleaned if value.casefold() not in SAMPLE_PLACEHOLDERS))
    return []


def _collection_period(value):
    """The first and last day a collection_timestamp covers ("2016-06-22 00:00", "8/15/18", "2016"), or None.

    The third item is the date at the precision given: "2016-06-22", "2016-06" or "2016".
    """
    text = str(value).strip().split(" ")[0]
    for fmt, unit in (
        ("%Y-%m-%d", "day"),
        ("%m/%d/%y", "day"),
        ("%m/%d/%Y", "day"),
        ("%Y-%m", "month"),
        ("%Y", "year"),
    ):
        try:
            start = datetime.datetime.strptime(text, fmt).date()
        except ValueError:
            continue
        if unit == "day":
            return start, start, start.isoformat()
        if unit == "month":
            next_month = (start.replace(day=28) + datetime.timedelta(days=4)).replace(day=1)
            return start, next_month - datetime.timedelta(days=1), start.isoformat()[:7]
        return start, start.replace(month=12, day=31), start.isoformat()[:4]
    return None


def map_samples(samples):
    """Study-level fields from the study's sample information.

    Hosts become species, the countries of geo_loc_name (or the older country
    column) spatialCoverage, the collection timestamps temporalCoverage, and the
    sample types, body sites and sexes the sample aggregate. Placeholders,
    metagenome "hosts", blank and control sample types and future dates are
    left out. Qiita returns each column's values without sample ids and in no
    guaranteed order, so each column is summarized on its own: a blank's
    collection date, for example, can't be told apart from a sample's.
    """
    output = {}

    # Hosts by name; the hub's terms stage resolves them to taxa.
    hosts = {}
    for name in _sample_values(samples, "host_scientific_name"):
        if "metagenome" not in name.casefold():
            hosts.setdefault(name.casefold(), {"@type": "DefinedTerm", "name": name})
    if hosts:
        output["species"] = list(hosts.values())[:MAX_SAMPLE_TERMS]

    countries = {}
    for place in _sample_values(samples, "geo_loc_name") or _sample_values(samples, "country"):
        country = place.removeprefix("GAZ:").split(":")[0].strip()
        if country and country.casefold() not in SAMPLE_PLACEHOLDERS:
            countries.setdefault(country.casefold(), country)
    if countries:
        output["spatialCoverage"] = [
            {
                "@type": "AdministrativeArea",
                "name": country,
                "administrativeType": "country",
                "locationType": "collection",
            }
            for country in list(countries.values())[:MAX_SAMPLE_TERMS]
        ]

    today = datetime.date.today()
    periods = [
        period for value in _sample_values(samples, "collection_timestamp") if (period := _collection_period(value))
    ]
    periods = [(start, end, date) for start, end, date in periods if 1900 <= start.year and end <= today]
    if periods:
        output["temporalCoverage"] = {
            "@type": "TemporalInterval",
            "startDate": min((start, date) for start, _, date in periods)[1],
            "endDate": max((end, date) for _, end, date in periods)[1],
        }

    aggregate = {"@type": "Sample"}
    sample_types = [value for value in _sample_values(samples, "sample_type") if not CONTROL_SAMPLE.search(value)]
    if sample_types:
        aggregate["sampleType"] = [{"@type": "DefinedTerm", "name": value} for value in sample_types[:MAX_SAMPLE_TERMS]]
    body_sites = {}
    for value in _sample_values(samples, "host_body_site"):
        site = re.sub(r"^uberon:", "", value, flags=re.IGNORECASE).strip()
        if site and site.casefold() not in SAMPLE_PLACEHOLDERS:
            body_sites.setdefault(site.casefold(), site)
    if body_sites:
        aggregate["anatomicalStructure"] = [
            {"@type": "DefinedTerm", "name": site} for site in list(body_sites.values())[:MAX_SAMPLE_TERMS]
        ]
    if sexes := sorted(
        {SEXES[value.casefold()] for value in _sample_values(samples, "host_sex", "sex") if value.casefold() in SEXES}
    ):
        aggregate["sex"] = sexes
    if len(aggregate) > 1:
        output["aggregateElement"] = aggregate
    return output


def _link_texts(value):
    """The values in a listing HTML field: the text of each anchor, or the comma-separated text."""
    texts = LINK_TEXT.findall(value) or value.split(",")
    return [html.unescape(re.sub(r"<[^>]+>", "", text)).strip() for text in texts]


def map_publications(pubs):
    """The study's publications, from the listing's `pubs` links, as NDE citation fields.

    DOIs become citation stubs the hub's citations stage completes; PubMed and
    PMC IDs go to `pmids` and `pmcs`, which the same stage turns into citations.
    The study's own `doi` is left unset: Qiita does not mint study DOIs.
    """
    dois, pmids, pmcids = {}, [], []
    for publication in _link_texts(pubs):
        if PMID.fullmatch(publication):
            pmids.append(publication)
        elif PMCID.fullmatch(publication):
            pmcids.append(publication.upper())
        else:
            for doi in DOI.findall(publication):
                doi = doi.rstrip(".")
                dois.setdefault(doi.casefold(), doi)

    output = {}
    if dois:
        output["citation"] = [{"@type": "ScholarlyArticle", "doi": doi} for doi in dois.values()]
    if pmids:
        output["pmids"] = ",".join(dict.fromkeys(pmids))
    if pmcids:
        output["pmcs"] = ",".join(dict.fromkeys(pmcids))
    return output


def map_downloads(study_id, study):
    """Qiita's no-login downloads of a public study, from what the listing says it has."""
    distribution = []
    if study.get("artifact_biom_ids"):
        distribution.append(
            {
                "@type": "DataDownload",
                "name": "BIOM tables and mapping files",
                "description": "All of the study's public BIOM tables, each with its mapping file, in one zip file.",
                "contentUrl": BIOM_DOWNLOAD_URL.format(study_id),
                "encodingFormat": "application/zip",
            }
        )
    if study.get("number_samples_collected"):
        distribution.append(
            {
                "@type": "DataDownload",
                "name": "Sample information",
                "description": "The study's sample information file, in a zip file.",
                "contentUrl": SAMPLE_INFO_DOWNLOAD_URL.format(study_id),
                "encodingFormat": "application/zip",
            }
        )
    return distribution


def map_study(study, samples=None):
    """Map one study of the listing, and its sample information if fetched, to an NDE Dataset."""
    output = {
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "Qiita",
            "url": f"{BASE_URL}/",
            "versionDate": datetime.date.today().isoformat(),
        },
        "@type": "Dataset",
        # The crawler lists public studies only, and Qiita serves their
        # processed data and sample information without a login.
        "conditionsOfAccess": "Open",
        "isAccessibleForFree": True,
    }

    if study_abstract := study.get("study_abstract"):
        output["description"] = study_abstract

    study_id = study.get("study_id")
    if study_id:
        study_url = get_public_study_url(study_id)
        output["url"] = study_url
        output["includedInDataCatalog"]["archivedAt"] = study_url
        output["_id"] = f"qiita_{study_id}"
        output["identifier"] = [str(study_id)]

        if distribution := map_downloads(study_id, study):
            output["distribution"] = distribution

    if study_title := study.get("study_title"):
        output["name"] = study_title

    # The alias is a short name, unless it only repeats the title or the ID.
    alias = str(study.get("study_alias") or "").strip()
    if alias and alias.casefold() not in (str(study_title or "").strip().casefold(), str(study_id)):
        output["alternateName"] = alias

    if study_tags := study.get("study_tags"):
        output["keywords"] = study_tags

    # if owner := study.get('owner'):
    #     print(owner)

    # The PI's mailto link is never kept, only its name.
    if pi := study.get("pi"):
        name = next(iter(_link_texts(pi)), "")
        if name and name != "None":
            output["author"] = {"@type": "Person", "name": name}

    if pubs := study.get("pubs"):
        output.update(map_publications(pubs))

    # One study can have several EBI accessions, comma-separated.
    if ebi_study_accession := study.get("ebi_study_accession"):
        accessions = list(dict.fromkeys(a.strip() for a in str(ebi_study_accession).split(",") if a.strip()))
        if accessions:
            output.setdefault("identifier", []).extend(accessions)
            pages = [ENA_URL.format(accession) for accession in accessions]
            output["mainEntityOfPage"] = pages[0] if len(pages) == 1 else pages

    # Qiita's data types (16S, Metagenomic, ...), curated to ontology terms at upload.
    if data_types := sorted({t.strip() for t in study.get("preparation_data_types") or [] if t and t.strip()}):
        output["measurementTechnique"] = [{"@type": "DefinedTerm", "name": data_type} for data_type in data_types]

    sample_fields = map_samples(samples or {})
    if number_samples := study.get("number_samples_collected"):
        output["sample"] = {
            "@type": "SampleCollection",
            "numberOfItems": {"@type": "QuantitativeValue", "value": number_samples, "unitText": "sample"},
        }
    if aggregate := sample_fields.pop("aggregateElement", None):
        output.setdefault("sample", {"@type": "SampleCollection"})["aggregateElement"] = aggregate
    output.update(sample_fields)

    return output


def parse():
    studies = retrieve_study_metadata()
    count = 0
    logger.info("Parsing study metadata")
    for study in studies:
        count += 1
        logger.info(f"Parsing study {count} of {len(studies)}")
        if count % 50 == 0:
            logger.info("Parsed %s studies", count)

        # A study whose sample information can't be read still gets its record.
        samples = None
        if study.get("study_id") and study.get("number_samples_collected"):
            try:
                samples = retrieve_study_samples(study["study_id"])
            except (requests.exceptions.RequestException, ValueError) as error:
                logger.warning("No sample information for study %s: %s", study["study_id"], error)

        yield map_study(study, samples)
