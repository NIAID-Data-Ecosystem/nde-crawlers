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
    url = f"{BASE_URL}/study/description/sample_template/columns/?study_id={study_id}"
    r = session.get(url)

    result = []

    for column_name in r.json()["values"]:
        url = f"{BASE_URL}/study/description/sample_template/columns/?study_id={study_id}&column={column_name}"
        r = session.get(url)

        sample_dict = {"name": column_name, "values": []}

        for value in r.json()["values"]:
            count = r.json()["values"].count(value)
            value_dict = {"@type": "DefinedTerm", "name": value, "count": count}
            if value_dict not in sample_dict["values"]:
                sample_dict["values"].append(value_dict)

        result.append(sample_dict)

    return result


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


def map_study(study):
    """Map one study of the listing to an NDE Dataset."""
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

        # TODO use helper to import sample metadata to proper mapping
        # study_samples = retrieve_study_samples(study_id)
        # output['material'] = study_samples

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

    if number_samples := study.get("number_samples_collected"):
        output["sample"] = {
            "@type": "SampleCollection",
            "numberOfItems": {"@type": "QuantitativeValue", "value": number_samples, "unitText": "sample"},
        }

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

        yield map_study(study)
