import copy
import datetime
import logging
import re
import time

import requests
from api_secret import API_KEY

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")


# Publisher names as CREID submitters typed them -> the repository's own spelling.
PUBLISHER_NAMES = {
    "NCBI Bioproject": "NCBI BioProject",
    "Bioproject": "BioProject",
    "Havard Dataverse": "Harvard Dataverse",
    "NCBI Geo": "NCBI GEO",
    "Genbank": "GenBank",
}


# The fields whose values are terms: names, or links to an ontology's term
TERM_FIELDS = (
    "measurementTechnique",
    "infectiousAgent",
    "healthCondition",
    "infectiousDisease",
    "species",
    "variableMeasured",
    "keywords",
)
# A GISAID accession, with or without its number
GISAID_ID = re.compile(r"EPI_ISL(_\d+)?")


def is_leftover(term):
    """Whether an organism or condition is no name at all: digits and punctuation alone ("19", "-42"), or a GISAID accession."""
    if not isinstance(term, str):
        return False
    return not any(character.isalpha() for character in term) or bool(GISAID_ID.fullmatch(term.strip()))


def without_emails(value):
    """`value` without the e-mail addresses in it: contacts' addresses are left out, as for the other sources."""
    if isinstance(value, dict):
        return {key: without_emails(item) for key, item in value.items() if key != "email"}
    if isinstance(value, list):
        return [without_emails(item) for item in value]
    return value


def process_affiliations(author):
    aff_list = []
    affiliations = author.get("affiliation")
    if isinstance(affiliations, list):
        for affiliation in affiliations:
            if isinstance(affiliation, str):
                aff_list.append({"@type": "Organization", "name": affiliation})
        if aff_list:
            author["affiliation"] = aff_list
    elif isinstance(affiliations, str):
        author["affiliation"] = {"@type": "Organization", "name": affiliations}


def process_authors(authors):
    # DDE submitters leave the author @type off; the schema needs Person or Organization.
    for author in authors if isinstance(authors, list) else [authors]:
        if isinstance(author, dict):
            author.setdefault("@type", "Person")
            process_affiliations(author)
    return authors


def query_bioportal(iri):
    """
    Fetches the descendants of a given concept in a specified ontology from BioPortal.

    :param ontology: The acronym of the ontology in BioPortal.
    :param concept_id: The ID of the concept to fetch the descendants for.
    :param api_key: Your BioPortal API key.
    :return: A list of child concepts.
    """

    base_url = "https://data.bioontology.org"
    headers = {"Authorization": f"apikey token={API_KEY}"}

    try:
        response = requests.get(f"{base_url}/search?q={iri}&require_exact_match=true", headers=headers)

        if response.status_code != 200:
            logger.error(
                f"Error fetching page: {base_url}/search?q={iri}&require_exact_match=true HTTP: {response.status_code}"
            )
            return iri, False

        data = response.json()
    except (requests.exceptions.JSONDecodeError, ValueError) as e:
        logger.error("Non-JSON response returned from BioPortal for %s: %s", iri, e)
        return iri, False
    except requests.exceptions.RequestException as e:
        logger.error("Request failed for BioPortal %s: %s", iri, e)
        return iri, False

    collection = data.get("collection") if isinstance(data, dict) else None
    if not collection:
        logger.info("Could not find alternateNames in bioportal for: %s", iri)
        return iri, False

    concept = collection[0] if isinstance(collection, list) else collection

    pref_label = concept.get("prefLabel")
    if not pref_label:
        logger.info("BioPortal result missing prefLabel for: %s", iri)
        return iri, False

    lookup = {
        "@type": "DefinedTerm",
        "name": pref_label,
        "url": iri,
        "curatedBy": {
            "@type": "SoftwareApplication",
            "name": "Data Discovery Engine",
            "url": "https://discovery.biothings.io/",
            "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
        },
        "isCurated": True,
    }

    synonyms = concept.get("synonym")
    if synonyms:
        lookup["alternateName"] = synonyms

    return lookup, True


USER_AGENT = "nde-dde-crawler/0.1"
OLS_TERMS_URL = "https://www.ebi.ac.uk/ols4/api/terms"
# Links to a term that carry no http IRI of it: a MeSH record's page, an OLS term page and a Wikidata item.
MESH_LINK = re.compile(r"https://id\.nlm\.nih\.gov/mesh/([A-Z]\d+)(?:\.html)?/?")
OLS_PAGE = re.compile(r"https://www\.ebi\.ac\.uk/ols4?/ontologies/\S*[?&]short_form=([\w.-]+)")
WIKIDATA_LINK = re.compile(r"https://www\.wikidata\.org/(?:wiki|entity)/(Q\d+)")
# link -> the term it was looked up as, so that a term is asked for once in a crawl
_lookups = {}


def mesh_name(mesh_id):
    """A MeSH record's name by its identifier (D007239), from NCBI's E-utilities. None when there is no such record."""
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    search = {"db": "mesh", "term": f"{mesh_id}[MHUI]", "retmode": "json"}
    uids = requests.get(url + "esearch.fcgi", params=search, timeout=60).json().get("esearchresult", {}).get("idlist")
    if not uids or len(uids) != 1:
        return None
    time.sleep(0.5)
    summary = requests.get(url + "esummary.fcgi", params={"db": "mesh", "id": uids[0], "retmode": "json"}, timeout=60)
    record = summary.json().get("result", {}).get(uids[0], {})
    names = record.get("ds_meshterms") or []
    return names[0] if names and record.get("ds_meshui") == mesh_id else None


def query_link(iri):
    """The term behind an https link that has no http IRI in it. (iri, False) for a link of another kind."""
    if match := MESH_LINK.fullmatch(iri):
        term = {"name": mesh_name(match.group(1)), "identifier": match.group(1), "url": iri, "inDefinedTermSet": "MeSH"}
    elif match := OLS_PAGE.fullmatch(iri):
        response = requests.get(OLS_TERMS_URL, params={"short_form": match.group(1)}, timeout=60)
        terms = response.json().get("_embedded", {}).get("terms") or []
        found = next((term for term in terms if term.get("is_defining_ontology")), terms[0] if terms else {})
        term = {"name": found.get("label"), "url": found.get("iri"), "inDefinedTermSet": found.get("ontology_prefix")}
    elif match := WIKIDATA_LINK.fullmatch(iri):
        url = f"https://www.wikidata.org/wiki/Special:EntityData/{match.group(1)}.json"
        # Wikidata answers 403 to the requests library's own client name.
        item = requests.get(url, timeout=60, headers={"User-Agent": USER_AGENT}).json()
        item = item.get("entities", {}).get(match.group(1), {})
        term = {"name": item.get("labels", {}).get("en", {}).get("value"), "identifier": match.group(1), "url": iri}
        term["inDefinedTermSet"] = "Wikidata"
    else:
        return iri, False
    time.sleep(0.5)
    if not term["name"]:
        return iri, False
    lookup = {
        "@type": "DefinedTerm",
        **term,
        "curatedBy": {
            "@type": "SoftwareApplication",
            "name": "Data Discovery Engine",
            "url": "https://discovery.biothings.io/",
            "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
        },
        "isCurated": True,
    }
    return lookup, True


def query_ols(iri):
    """The term a link stands for, each link asked for once in a crawl. See `look_up`."""
    if iri in _lookups:
        return copy.deepcopy(_lookups[iri]), True
    info, is_url = look_up(iri)
    if is_url:
        _lookups[iri] = copy.deepcopy(info)
    return info, is_url


def look_up(iri):
    """Gets the name field of measurementTechnique, infectiousAgent, healthCondition (infectiousDisease), species, and variableMeasured in our nde schema

    ols api doc here: https://www.ebi.ac.uk/ols4/swagger-ui/index.html
    Returns the formatted dictionary {name: ####, url: ####} if an url was given or {name: ####}
    """

    pattern = re.compile("^https?://")

    if pattern.match(iri):
        iri_http = re.search(r"(?P<url>http?://[^\s]+)", iri)
        if iri_http:
            params = {
                # The term's IRI is the first http link: the link itself, or the one inside an https
                # page link such as Ontobee's (https://www.ontobee.org/ontology/NCBITaxon?iri=http://...).
                "iri": iri_http.group("url")
            }
        else:
            return query_link(iri)

        try:
            response = requests.get(OLS_TERMS_URL, params, timeout=60)
            request = response.json()
        except (requests.exceptions.JSONDecodeError, ValueError) as e:
            logger.warning("Failed to get valid JSON from OLS for %s: %s. Querying bioportal.", iri, e)
            return query_bioportal(iri)
        # no documentation on how many requests can be made
        time.sleep(0.5)

        if not request.get("_embedded"):
            logger.info("Could not get request from ols. %s Querying bioportal.", iri)
            return query_bioportal(iri)

        lookup = {
            "@type": "DefinedTerm",
            "name": request["_embedded"]["terms"][0]["label"],
            "url": iri,
            "inDefinedTermSet": request["_embedded"]["terms"][0]["ontology_prefix"],
            "curatedBy": {
                "@type": "SoftwareApplication",
                "name": "Data Discovery Engine",
                "url": "https://discovery.biothings.io/",
                "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
            },
            "isCurated": True,
        }
        if alternate_name := request["_embedded"]["terms"][0]["annotation"].get("alternative label"):
            lookup["alternateName"] = alternate_name
        elif alternate_name := request["_embedded"]["terms"][0].get("synonyms"):
            lookup["alternateName"] = alternate_name
        else:
            logger.info(f"Does not have an alternateName: {iri}")

        return lookup, True
    else:
        return iri, False


def format_query_ols(iri):
    """
    Formats the query_ols return value to fit our schema for variableMeasured, measurementTechnique, infectiousAgent, infectiousDisease, and species
    Returns the formatted dictionary {name: ####, url: ####} if an url was given or {name: ####}
    """
    try:
        info, is_url = query_ols(iri)
        if is_url:
            return info
        else:
            return {"@type": "DefinedTerm", "name": info}
    except Exception as e:
        logger.error("Unexpected error in format_query_ols for %s: %s. Returning simple name format.", iri, e)
        return {"@type": "DefinedTerm", "name": str(iri)}


def format_query_ky(iri):
    """
    Formats the query_ols return value to fit our schema for keywords
    Returns the formatted keyword
    """
    try:
        info, is_url = query_ols(iri)
        if is_url:
            return info["name"]
        else:
            return info
    except Exception as e:
        logger.error("Unexpected error in format_query_ky for %s: %s. Returning original value.", iri, e)
        return str(iri)


# An EDAM topic's IRI. The other sources write a topic with the identifier "topic_NNNN" in the EDAM term set.
EDAM_TOPIC = re.compile(r"https?://edamontology\.org/(topic_\d+)")
# term IRI -> its label, or None when OLS doesn't have the term
_ols_labels = {}


def ols_label(iri):
    """A term's label from OLS, as the ontology that defines the term gives it. None when OLS has none or fails."""
    if iri in _ols_labels:
        return _ols_labels[iri]
    try:
        response = requests.get(OLS_TERMS_URL, params={"iri": iri}, timeout=60)
        response.raise_for_status()
        terms = response.json().get("_embedded", {}).get("terms") or []
    except (requests.exceptions.RequestException, ValueError, AttributeError) as e:
        logger.warning("OLS lookup of %s failed: %s", iri, e)
        return None
    finally:
        time.sleep(0.5)
    term = next((term for term in terms if term.get("is_defining_ontology")), terms[0] if terms else {})
    _ols_labels[iri] = term.get("label")
    return _ols_labels[iri]


def topic_term(topic):
    """A topicCategory value, an IRI or an object, as a DefinedTerm named from OLS."""
    term = {"@type": "DefinedTerm", **topic} if isinstance(topic, dict) else {"@type": "DefinedTerm", "url": topic}
    url = term.get("url")
    if isinstance(url, str):
        if match := EDAM_TOPIC.fullmatch(url):
            term["identifier"] = match.group(1)
            term["inDefinedTermSet"] = "EDAM"
        if not term.get("name") and (label := ols_label(url)):
            term["name"] = label
    return term


def parse():
    # initial request to find total number of hits
    url = "https://discovery.biothings.io/api/dataset/query?q=_meta.guide:%22/guide/niaid/ComputationalTool%22%20OR%20_meta.guide:%22/guide/niaid%22%20OR%20_meta.guide:%22/guide/nde/ResourceCatalog%22%20OR%20_meta.guide:%22/guide/creid%22%20OR%20_meta.guide:%22/guide/revampp%22&sort=-_ts.last_updated"
    request = requests.get(url).json()
    # get the number of pages to paginate through
    total = request["total"]
    pages = (total - 1) // 1000
    count = 0
    logger.info("Starting requests...")
    # paginate through the requests
    for page in range(pages + 1):
        url = (
            "https://discovery.biothings.io/api/dataset/query?q=_meta.guide:%22/guide/niaid/ComputationalTool%22%20OR%20_meta.guide:%22/guide/niaid%22%20OR%20_meta.guide:%22/guide/nde/ResourceCatalog%22%20OR%20_meta.guide:%22/guide/creid%22%20OR%20_meta.guide:%22/guide/revampp%22&sort=-_ts.last_updated&size=1000&from="
            + str(page * 1000)
        )
        request = requests.get(url).json()
        for hit in request["hits"]:
            count += 1
            if count % 100 == 0:
                logger.info("Parsed %s records", count)

            # The CREID guide names its publisher field "sdPublisher ", with a space at the end.
            for key in [key for key in hit if key != key.strip()]:
                hit.setdefault(key.strip(), hit.pop(key))
            # A publisher given as text becomes an Organization, with its misspellings put right.
            if isinstance(publisher := hit.get("sdPublisher"), str):
                if name := publisher.strip():
                    hit["sdPublisher"] = {"@type": "Organization", "name": PUBLISHER_NAMES.get(name, name)}
                else:
                    del hit["sdPublisher"]
            # One record gives its paper under "citation pmid".
            if pmid := hit.pop("citation pmid", None):
                hit["pmids"] = f"{hit['pmids']},{pmid}" if hit.get("pmids") else str(pmid)
            # A few terms are typed with a space before or after, which keeps them from matching their mapping.
            for field in TERM_FIELDS:
                if isinstance(hit.get(field), list):
                    hit[field] = [term.strip() if isinstance(term, str) else term for term in hit[field]]
                elif isinstance(hit.get(field), str):
                    hit[field] = hit[field].strip()
            # Some submissions list text-mined leftovers as organisms and conditions.
            for field in ("infectiousAgent", "species", "healthCondition", "infectiousDisease"):
                if isinstance(hit.get(field), list):
                    hit[field] = [term for term in hit[field] if not is_leftover(term)]
                elif is_leftover(hit.get(field)):
                    del hit[field]

            # adjust @type value to fit our schema
            if nde_type := hit.pop("@type", None):
                nde_type = nde_type.split(":")[-1]
                if "Dataset" in nde_type:
                    nde_type = "Dataset"
                elif "ComputationalTool" in nde_type:
                    nde_type = "ComputationalTool"
            else:
                nde_type = "Dataset"

            hit["@type"] = nde_type
            included_in_data_catalog = [
                {
                    "@type": "DataCatalog",
                    "name": "Data Discovery Engine (DDE)",
                    "url": "https://discovery.biothings.io/",
                    "versionDate": datetime.date.today().isoformat(),
                    "archivedAt": "https://discovery.biothings.io/resource/" + hit["_id"].lower(),
                }
            ]
            # A catalog the record names itself (N3C Datasets) is kept after DDE's. Such a catalog has
            # no page for the record, so its own link stands in for where the record is kept.
            source_catalogs = hit.get("includedInDataCatalog") or []
            for catalog in source_catalogs if isinstance(source_catalogs, list) else [source_catalogs]:
                if isinstance(catalog, dict) and "Data Discovery Engine" not in str(catalog.get("name")):
                    catalog = {"@type": "DataCatalog", **catalog}
                    catalog.setdefault("archivedAt", catalog.get("url"))
                    if catalog.get("name") and catalog["archivedAt"]:
                        included_in_data_catalog.append(catalog)

            # add sourceOrganization (as determined by the DDE portal to which the record was submitted) - this can be determined based on the @context
            source_organization = None
            # add revampp to included in sourceOrganization
            if hit.get("@context") and "revampp" in hit.get("@context"):
                source_organization = [
                    {
                        "@type": "ResearchProject",
                        "name": "NIAID ReVAMPP Network",
                        "abstract": 'Research and Development of Vaccines and Monoclonal Antibodies for Pandemic Preparedness (ReVAMPP) is a research network dedicated to developing vaccines and monoclonal antibodies for pandemic preparedness by studying "prototype pathogens" from virus families with high pandemic potential. The network conducts fundamental research to accelerate the development of countermeasures against emerging viral threats.',
                        "description": "Research and Development of Vaccines and Monoclonal Antibodies for Pandemic Preparedness (ReVAMPP) is a pandemic preparedness research network designed to conduct fundamental basic through IND-enabling translational research on representative viruses, or \u201cprototype pathogens,\u201d within specific virus families. The virus families that the ReVAMPP network study contain many viruses that have caused human disease for millennia\u2014many of which have a high likelihood of becoming pandemic threats in the future. For more information, visit the NIAID program page: https://www.niaid.nih.gov/research/vaccines-and-monoclonal-antibodies-pandemic-preparedness-revampp",
                        "alternateName": [
                            "ReVAMPP",
                            "Research and Development of Vaccines and Monoclonal Antibodies for Pandemic Preparedness",
                        ],
                        "url": "https://revampp.org/",
                        "parentOrganization": ["NIAID"],
                    }
                ]

            # add creid to included in sourceOrganization
            if hit.get("@context") and "creid" in hit.get("@context"):
                source_organization = [
                    {
                        "@type": "ResearchProject",
                        "name": "NIAID CREID Network",
                        "abstract": "The Centers for Research in Emerging Infectious Diseases (CREID) Network is a global consortium of research centers focused on studying emerging and re-emerging infectious diseases in regions prone to outbreaks. These centers conduct surveillance, research, and response efforts to better mitigate future infectious disease threats.",
                        "description": "The Centers for Research in Emerging Infectious Diseases (CREID) Network is a coordinated group of emerging infectious disease research centers situated in regions around the globe where emerging and re-emerging infectious disease outbreaks are likely to occur.",
                        "alternateName": ["CREID", "Centers for Research in Emerging Infectious Disease"],
                        "url": "https://creid-network.org/",
                        "parentOrganization": "NIAID",
                    }
                ]

            # all of niaid systems biology is a subset of niaid data ecosystem but if nde is in the context then it is not part of niaid systems biology
            # if the above comment confuses the reader, think of it like the story of oedipus
            if (
                hit.get("@context")
                and "niaid" in hit.get("@context")
                and "nde" not in hit.get("@context")
                and "creid" not in hit.get("@context")
            ):
                source_organization = [
                    {
                        "@type": "ResearchProject",
                        "name": "NIAID Systems Biology",
                        "abstract": "The NIAID/Division of Microbiology and Infectious Diseases (DMID) Systems Biology Consortium for Infectious Diseases brings together interdisciplinary scientists across microbiology, immunology, infectious diseases, computational biology, and advanced data science. Their collaborative work integrates experimental and computational approaches, including machine learning and mathematical modeling.",
                        "description": "The NIAID/Division of Microbiology and Infectious Diseases (DMID) Systems Biology Consortium for Infectious Diseases is a group of interdisciplinary scientists that bridge disparate scientific disciplines including microbiology, immunology, infectious diseases, microbiome, mathematics, physics, bioinformatics, computational biology, machine learning, statistical methods, and mathematical modeling.",
                        "alternateName": ["NIAID Systems Biology Consortium for Infectious Diseases", "NIAID SysBio"],
                        "url": "https://www.niaid.nih.gov/research/systems-biology-consortium",
                        "parentOrganization": "NIAID",
                    }
                ]

            hit["includedInDataCatalog"] = included_in_data_catalog
            if source_organization:
                hit["sourceOrganization"] = source_organization

            if citations := without_emails(hit.get("citation")):
                if not isinstance(citations, list):
                    citations = [citations]
                # Submitters omit the citation @type or use a non-work type such as
                # Organization. A pmid means a paper; anything else is a CreativeWork.
                for citation in citations:
                    if pmid := citation.get("pmid"):
                        citation["@type"] = "ScholarlyArticle"
                        hit["pmids"] = (
                            hit.get("pmids") + "," + str(pmid).lstrip("0") if hit.get("pmids") else str(pmid)
                        )
                    elif citation.get("@type") != "ScholarlyArticle":
                        citation["@type"] = "CreativeWork"

                # Use list comprehension to filter out citations with a PMID
                hit["citation"] = [
                    citation
                    for citation in citations
                    if not (citation.get("pmid") and citation.get("@type") == "ScholarlyArticle")
                ]
                if not hit["citation"]:
                    del hit["citation"]

            # remove nonetypes from distribution
            if distribution := hit.pop("distribution", None):
                if isinstance(distribution, list):
                    hit["distribution"] = [{k: v for k, v in d.items() if v is not None} for d in distribution]
                else:
                    hit["distribution"] = {k: v for k, v in distribution.items() if v is not None}

            # add displayName to about
            if about := hit.get("about", None):
                if not isinstance(about, list):
                    about = [about]

                for a in about:
                    if (name := a.get("name", None)) and name.casefold() != "biosample":
                        a["displayName"] = re.sub(r"(?<!^)(?=[A-Z])", " ", name)

            # rename our id value and creator to author
            if authors := hit.pop("creator", None):
                hit["author"] = process_authors(without_emails(authors))

            # Adjust URL based on type
            if hit["@type"] == "Dataset":
                url = "https://discovery.biothings.io/dataset/" + hit["_id"]
                hit["url"] = url
                # DDE's own entry is the first one
                hit["includedInDataCatalog"][0]["archivedAt"] = url
            elif hit["@type"] == "ComputationalTool":
                hit["includedInDataCatalog"][0]["archivedAt"] = hit["url"]
                logger.info("ComputationalTool: %s", hit["url"])
            hit["_id"] = "dde_" + hit["_id"].lower()

            # adjust date values
            if dates := hit.pop("_ts", None):
                hit["dateCreated"] = datetime.datetime.fromisoformat(dates["date_created"]).date().isoformat()
                hit["dateModified"] = datetime.datetime.fromisoformat(dates["last_updated"]).date().isoformat()

            # query the ols to get measurementTechnique, infectiousAgent, healthCondition (infectiousDisease), and species
            if mts := hit.pop("measurementTechnique", None):
                if type(mts) is list:
                    hit["measurementTechnique"] = []
                    for mt in mts:
                        hit["measurementTechnique"].append(format_query_ols(mt))
                else:
                    hit["measurementTechnique"] = format_query_ols(mts)

            if ias := hit.pop("infectiousAgent", None):
                if type(ias) is list:
                    hit["infectiousAgent"] = []
                    for ia in ias:
                        hit["infectiousAgent"].append(format_query_ols(ia))
                else:
                    hit["infectiousAgent"] = format_query_ols(ias)

            if hcs := hit.pop("healthCondition", None):
                hit["healthCondition"] = []
                if type(hcs) is list:
                    for hc in hcs:
                        hit["healthCondition"].append(format_query_ols(hc))
                else:
                    hit["healthCondition"].append(format_query_ols(hcs))

            # infectious disease is deprecated change to healthCondition
            if ids := hit.pop("infectiousDisease", None):
                if not hit.get("healthCondition"):
                    hit["healthCondition"] = []
                if type(ids) is list:
                    for i_d in ids:
                        hit["healthCondition"].append(format_query_ols(i_d))
                else:
                    hit["healthCondition"].append(format_query_ols(ids))

            if species := hit.pop("species", None):
                if type(species) is list:
                    hit["species"] = []
                    for a_species in species:
                        hit["species"].append(format_query_ols(a_species))
                else:
                    hit["species"] = format_query_ols(species)

            # TODO update variableMeasured when we have update pubtator helper
            if vms := hit.pop("variableMeasured", None):
                if type(vms) is list:
                    hit["variableMeasured"] = []
                    for vm in vms:
                        hit["variableMeasured"].append(format_query_ols(vm))
                else:
                    hit["variableMeasured"] = format_query_ols(vms)

            if keywords := hit.pop("keywords", None):
                if type(keywords) is list:
                    hit["keywords"] = []
                    for keyword in keywords:
                        hit["keywords"].append(format_query_ky(keyword))
                else:
                    hit["keywords"] = format_query_ky(keywords)

            # fix temporalCoverage
            if temporalCoverage := hit.pop("temporalCoverage", None):
                if isinstance(temporalCoverage, list):
                    hit["temporalCoverage"] = [{"@type": "TemporalInterval", **tc} for tc in temporalCoverage]
                else:
                    hit["temporalCoverage"] = {"@type": "TemporalInterval", **temporalCoverage}

            # fix topicCategory
            if topicCategory := hit.pop("topicCategory", None):
                if not isinstance(topicCategory, list):
                    topicCategory = [topicCategory]
                topic_categories = [topic_term(topic) for topic in topicCategory if isinstance(topic, (str, dict))]
                if topic_categories:
                    hit["topicCategory"] = topic_categories

            # A resource catalog's submission guidelines come as links and are kept as CreativeWorks.
            if principles := hit.get("publishingPrinciples"):
                works = [
                    {"@type": "CreativeWork", **work} if isinstance(work, dict) else {"@type": "CreativeWork", "url": work}
                    for work in (principles if isinstance(principles, list) else [principles])
                ]
                hit["publishingPrinciples"] = works if isinstance(principles, list) else works[0]

            # remove unnecessary values
            hit.pop("_meta", None)
            hit.pop("_score", None)
            hit.pop("@context", None)
            # The schema gives a version, as text, to these types only.
            if hit["@type"] not in ("Dataset", "ResourceCatalog", "DataCollection") or not isinstance(hit.get("version"), str):
                hit.pop("version", None)

            yield hit

    if count == total:
        logger.info("Total number of documents parsed: %s", total)
    else:
        logger.warning(
            "Did not parse all the records \n" "Total number parsed: %s \n Total number of documents: %s", count, total
        )
