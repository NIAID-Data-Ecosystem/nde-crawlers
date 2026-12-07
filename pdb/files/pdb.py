import logging
import re
from datetime import date

import requests
from tenacity import retry, retry_if_result, stop_after_attempt, wait_fixed

# Create a logger called "nde_crawlers"
logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

PDB_API = "https://data.rcsb.org/rest/v1/core/entry"
STRUCTURE_URL = "https://www.rcsb.org/structure/{}"
PDB_CATALOG = {"@type": "DataCatalog", "name": "Protein Data Bank (PDB)", "url": "https://www.rcsb.org/"}

# The databases of related entries we link to: their catalog and record page.
RELATED_DATABASES = {
    "PDB": (PDB_CATALOG, STRUCTURE_URL),
    "EMDB": (
        {"@type": "DataCatalog", "name": "Electron Microscopy Data Bank (EMDB)", "url": "https://www.ebi.ac.uk/emdb/"},
        "https://www.ebi.ac.uk/emdb/{}",
    ),
    "BMRB": (
        {"@type": "DataCatalog", "name": "Biological Magnetic Resonance Data Bank (BMRB)", "url": "https://bmrb.io/"},
        "https://bmrb.io/data_library/summary/index.php?bmrbId={}",
    ),
}
# External references that are related entries, not the same entry, by their database.
RELATED_REFERENCE_TYPES = {"EM DATA RESOURCE": "EMDB", "BMRB": "BMRB"}
# External references to the raw data a structure was solved from, by their
# repository: IRRMC (proteindiffraction.org) DOIs and SBGrid Data Bank DOIs.
RAW_DATA_REFERENCES = {
    "PROTEIN DIFFRACTION": (
        "Raw diffraction data",
        {
            "@type": "DataCatalog",
            "name": "Integrated Resource for Reproducibility in Macromolecular Crystallography (IRRMC)",
            "url": "https://proteindiffraction.org/",
        },
    ),
    "SB GRID": (
        "Raw experimental data",
        {"@type": "DataCatalog", "name": "SBGrid Data Bank", "url": "https://data.sbgrid.org/"},
    ),
}

# The physical state of the sample by experimental method, per Ginger's rules.
SAMPLE_STATES = {
    "X-RAY DIFFRACTION": ("crystalline",),
    "NEUTRON DIFFRACTION": ("crystalline",),
    "ELECTRON CRYSTALLOGRAPHY": ("crystalline", "vitrified"),
    "SOLUTION NMR": ("solution",),
}
# What an EM specimen's preparation flags say was done to it.
EM_SPECIMEN_PROCESSES = (
    ("vitrification_applied", "vitrification"),
    ("staining_applied", "negative staining"),
    ("embedding_applied", "embedding"),
    ("shadowing_applied", "shadowing"),
)
# em_experiment.aggregation_state values, as written in a sentence.
AGGREGATION_STATES = {"2D ARRAY": "2D array", "3D ARRAY": "3D array"}

# NIAID's Structural Genomics Centers for Infectious Diseases.
NIAID_SG_CENTERS = {"SSGCID", "CSGID", "CSBID"}
NIAID = "National Institute of Allergy and Infectious Diseases"

ORCID = re.compile(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]")
PDB_ID = re.compile(r"[0-9][A-Z0-9]{3}")
# DNA and RNA entities named only by their sequence or length, such as
# "DNA (5'-D(*CP*GP*CP*G)-3')", "5'-R(*UP*UP*G)-3'" or "DNA (25-MER)".
NUCLEIC_ACID_PLACEHOLDER = re.compile(r"\*|5'-[DR]\(|^(?:DNA|RNA)?\s*\(?\d+[- ]?MER\)?$", re.IGNORECASE)


# Define a function to print a message before retrying
def print_retry_message(retry_state):
    # Access the arguments passed to the retryable function
    args = retry_state.args
    if len(args) >= 2:  # Ensure both `url` and `params` are available
        url = args[0]
        payload = args[1]
        print(f"Retrying URL: {url}")
        print(f"Retrying Payload: {payload}")
    else:
        print("Retrying...")  # Fallback if arguments are not available


# Define a retryable function for making POST requests
@retry(
    stop=stop_after_attempt(5),
    wait=wait_fixed(2),
    after=print_retry_message,
    retry=retry_if_result(lambda resp: resp is not None and resp.get("result_set") is None),
)
def retryable_post(url, payload):
    response = requests.post(url, json=payload)
    if response.status_code == 999:
        logger.info("received end of PDB ids")
        return None
    try:
        resp_json = response.json()
    except Exception as e:
        logger.error(f"Error decoding JSON: {e}")
        return {"result_set": None}  # triggers retry
    return resp_json


@retry(stop=stop_after_attempt(5), wait=wait_fixed(2))
def retryable_get(url):
    return requests.get(url)


def paginate_through_PDB_ids(index=0):
    url = "https://www.rcsb.org/search/data"
    payload = {
        "report": "search_summary",
        "request": {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": [
                    {
                        "type": "group",
                        "logical_operator": "and",
                        "nodes": [
                            {
                                "type": "group",
                                "nodes": [
                                    {
                                        "type": "terminal",
                                        "service": "text",
                                        "parameters": {
                                            "attribute": "rcsb_entry_container_identifiers.entry_id",
                                            "operator": "exists",
                                            "negation": False,
                                        },
                                    },
                                    {
                                        "type": "terminal",
                                        "service": "text",
                                        "parameters": {
                                            "attribute": "rcsb_assembly_container_identifiers.assembly_id",
                                            "operator": "exists",
                                            "negation": False,
                                        },
                                    },
                                ],
                                "logical_operator": "and",
                            }
                        ],
                        "label": "text",
                    }
                ],
            },
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": index, "rows": 100},
                "results_content_type": ["experimental"],
                "sort": [{"sort_by": "score", "direction": "desc"}],
                "scoring_strategy": "combined",
            },
            "request_info": {"query_id": "4da2b4cda592c491ae23704f087ac9ad"},
        },
        "getDrilldown": False,
        "attributes": None,
    }

    response = retryable_post(url, payload)
    if response is None:
        return None, None

    # Each search result's summary has the entry's organisms and molecule names.
    ids = [(i["identifier"], i["data"]) for i in response["result_set"]]
    return ids, response["result_set_count"]


def get_PDB_ids():
    index = 0
    length = None
    while True:
        logger.info(f"Fetching PDB IDs starting from index {index}")
        ids, length = paginate_through_PDB_ids(index)
        if not ids:
            logger.warning(f"breaking index {index} length {length}, no new ids found")
            break
        for _id, summary in ids:
            yield _id, summary
        index += 100
        logger.info(f"index: {index}")
        if length is not None and index >= length:
            break


def parse():
    ids = get_PDB_ids()
    for i, (id, summary) in enumerate(ids, start=1):
        doc = getPDBmetadata(id, summary)
        if doc:
            yield doc

    logger.info(f"finished parsing {i} PDB metadata")


def getPDBmetadata(id, summary=None):
    summary = summary or {}
    organisms = summary.get("organisms")
    logger.info(f"Parsing url: {PDB_API}/{id} for id: {id}")
    try:
        resp = retryable_get(f"{PDB_API}/{id}")
    except Exception as e:
        logger.error(f"Error fetching metadata for ID {id}: {e}")
        return None
    if resp.status_code == 200:
        raw_data = resp.json()

        today = date.today().strftime("%Y-%m-%d")
        url = f"https://www.rcsb.org/structure/{raw_data['rcsb_id']}"

        md = {
            "@type": "Dataset",
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "archivedAt": url,
                "name": "Protein Data Bank (PDB)",
                "url": "https://www.rcsb.org/",
                "versionDate": date.today().isoformat(),
            },
            "license": "https://creativecommons.org/publicdomain/zero/1.0/",
            "conditionsOfAccess": "Open",
            "usageInfo": {"@type": "CreativeWork", "url": "https://www.rcsb.org/pages/policies"},
            "topicCategory": [
                {
                "@type": "DefinedTerm",
                "url": "http://edamontology.org/topic_2814",
                "name": "Protein structure analysis",
                "inDefinedTermSet": "EDAM"
                },
                {
                "@type": "DefinedTerm",
                "url": "http://edamontology.org/topic_0123",
                "name": "Protein properties",
                "inDefinedTermSet": "EDAM"
                }
            ],
            "variableMeasured": [
                {
                    "@type": "DefinedTerm",
                    "name": "Resolution",
                    "url": "http://purl.obolibrary.org/obo/NCIT_C47876",
                    "inDefinedTermSet": "NCIT",
                },
                {
                    "@type": "DefinedTerm",
                    "name": "Protein Structure",
                    "url": "http://edamontology.org/data_1460",
                    "inDefinedTermSet": "EDAM",
                },
            ],
        }
        if organisms:
            species = []
            for organism in organisms:
                if organism:
                    species.append({"@type": "DefinedTerm", "name": organism})
            if species:
                md["species"] = species

        md["name"] = raw_data["struct"]["title"]
        md["description"] = raw_data["struct"]["title"]
        md["_id"] = f"{raw_data['rcsb_id']}"
        pdb_database = next((db for db in raw_data.get("database_2", []) if db.get("database_id") == "PDB"), {})
        md["identifier"] = raw_data["rcsb_id"]
        # The extended PDB ID, as in pdb_00007r4i.
        if (extended_id := pdb_database.get("pdbx_database_accession")) and extended_id != md["identifier"]:
            md["identifier"] = [md["identifier"], extended_id]
        md["doi"] = pdb_database.get("pdbx_DOI") or f"10.2210/pdb{raw_data['rcsb_id'].lower()}/pdb"
        md["author"] = getAuthors(raw_data)
        if citations := getCitations(raw_data.get("citation") or []):
            md["citation"] = citations

        if raw_data.get("exptl"):
            mt_dict = {
                "x-ray diffraction": {
                    "@type": "DefinedTerm",
                    "name": "X-ray diffraction",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000156",
                    "inDefinedTermSet": "CHMO",
                },
                "solution nmr": {
                    "@type": "DefinedTerm",
                    "name": "solution-state nuclear magnetic resonance spectroscopy",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0002397",
                    "inDefinedTermSet": "CHMO",
                },
                "electron microscopy": {
                    "@type": "DefinedTerm",
                    "name": "electron microscopy",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000068",
                    "inDefinedTermSet": "CHMO",
                },
                "neutron diffraction": {
                    "@type": "DefinedTerm",
                    "name": "neutron diffraction",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000698",
                    "inDefinedTermSet": "CHMO",
                },
                "solid-state nmr": {
                    "@type": "DefinedTerm",
                    "name": "solid-state nuclear magnetic resonance spectroscopy",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000614",
                    "inDefinedTermSet": "CHMO",
                },
                "powder diffraction": {
                    "@type": "DefinedTerm",
                    "name": "powder X-ray diffraction",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000158",
                    "inDefinedTermSet": "CHMO",
                },
                "fluorescence transfer": {
                    "@type": "DefinedTerm",
                    "name": "fluorescence resonance energy transfer",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000064",
                    "inDefinedTermSet": "CHMO",
                },
                "epr": {
                    "@type": "DefinedTerm",
                    "name": "electron paramagnetic resonance spectroscopy",
                    "url": "http://purl.obolibrary.org/obo/MMO_0000710",
                    "inDefinedTermSet": "MMO",
                },
                "infrared spectroscopy": {
                    "@type": "DefinedTerm",
                    "name": "infrared absorption spectroscopy",
                    "url": "http://purl.obolibrary.org/obo/CHMO_0000630",
                    "inDefinedTermSet": "CHMO",
                },
                "fiber diffraction": {
                    "@type": "DefinedTerm",
                    "name": "Fiber Diffraction",
                    "url": "http://purl.uniprot.org/core/Fiber_Diffraction",
                    "inDefinedTermSet": "UNIPROT",
                },
                "electron crystallography": [
                    {
                        "@type": "DefinedTerm",
                        "name": "electron diffraction",
                        "url": "http://purl.obolibrary.org/obo/CHMO_0000142",
                        "inDefinedTermSet": "CHMO",
                    },
                    {
                        "@type": "DefinedTerm",
                        "name": "Crystallography",
                        "url": "http://purl.obolibrary.org/obo/NCIT_C16476",
                        "inDefinedTermSet": "NCIT",
                    },
                ],
                "solution scattering": {
                    "@type": "DefinedTerm",
                    "name": "small-angle scattering 3D molecular structure determination assay",
                    "url": "http://purl.obolibrary.org/obo/OBI_0002108",
                    "inDefinedTermSet": "OBI",
                },
                "theoretical model": {
                    "@type": "DefinedTerm",
                    "name": "In Silico Modeling",
                    "url": "http://purl.obolibrary.org/obo/NCIT_C189092",
                    "inDefinedTermSet": "NCIT",
                },
            }
            for technique in raw_data["exptl"]:
                if technique["method"].lower() in mt_dict:
                    if isinstance(mt_dict[technique["method"].lower()], list):
                        # If the technique has multiple entries, extend the list
                        md.setdefault("measurementTechnique", []).extend(mt_dict[technique["method"].lower()])
                    else:
                        # Otherwise, just append the single entry
                        md.setdefault("measurementTechnique", []).append(mt_dict[technique["method"].lower()])

        funding_list = []
        for funder in raw_data.get("pdbx_audit_support", []):
            funding = getFunding(funder)
            if funding is not None:
                funding_list.append(funding)
        if sg_funding := getStructuralGenomicsFunding(raw_data, funding_list):
            funding_list.append(sg_funding)
        if funding_list:
            md["funding"] = funding_list

        accession_info = raw_data["rcsb_accession_info"]
        md["dateCreated"] = accession_info["deposit_date"][0:10]
        md["datePublished"] = (accession_info.get("initial_release_date") or accession_info["deposit_date"])[0:10]
        md["dateModified"] = accession_info["revision_date"][0:10]
        md["distribution"] = [
            {
                "@type": "DataDownload",
                "contentUrl": f"https://www.rcsb.org/fasta/entry/{id}",
                "encodingFormat": "FASTA",
                "dateModified": md["dateModified"],
            },
            {
                "@type": "DataDownload",
                "contentUrl": f"https://files.rcsb.org/download/{id}.cif",
                "encodingFormat": "PDBx/mmCIF",
                "dateModified": md["dateModified"],
            },
            {
                "@type": "DataDownload",
                "contentUrl": f"https://files.rcsb.org/download/{id}.xml.gz",
                "encodingFormat": "PDB XML",
                "dateModified": md["dateModified"],
            },
        ]
        if raw_data.get("struct_keywords"):
            md["keywords"] = getKeywords(raw_data)
        # The structure's molecules (entities) are keywords too.
        if molecules := getMolecules(summary):
            known = {keyword.casefold() for keyword in md.get("keywords", [])}
            md["keywords"] = [*md.get("keywords", []), *(name for name in molecules if name.casefold() not in known)]
        # Integrative structures have no exptl block. Integrative modeling is an
        # analysis technique rather than a measurement, so it is a keyword.
        method = raw_data.get("rcsb_entry_info", {}).get("experimental_method")
        if not raw_data.get("exptl") and method == "Integrative":
            md["keywords"] = [*md.get("keywords", []), "Integrative modeling"]
        if credit_text := getCreditText(raw_data, pdb_database, md["doi"]):
            md["creditText"] = credit_text
        if sample := getSample(raw_data):
            md["sample"] = sample
        md["url"] = url
        md["curatedBy"] = {
            "@type": "Organization",
            "url": md["url"],
            "name": "The Protein Data Bank",
            "versionDate": today,
        }
        # EMDB maps and BMRB entries are related entries, not the same entry, so
        # they go to isRelatedTo; raw diffraction data the structure is based on
        # goes to isBasedOn; the other external references stay sameAs.
        if same_as := [
            ref["link"]
            for ref in raw_data.get("rcsb_external_references", [])
            if ref.get("link")
            and ref.get("type") not in RELATED_REFERENCE_TYPES
            and ref.get("type") not in RAW_DATA_REFERENCES
        ]:
            md["sameAs"] = same_as
        initial_models = getInitialModels(raw_data)
        if is_based_on := initial_models + getRawData(raw_data):
            md["isBasedOn"] = is_based_on
        # An initial model is usually also listed as a related entry.
        based_on = {model["identifier"] for model in initial_models}
        if related := [entry for entry in getRelatedEntries(raw_data) if entry["identifier"] not in based_on]:
            md["isRelatedTo"] = related
        if groups := getDepositGroups(raw_data):
            md["isPartOf"] = groups
        return md
    else:
        # logger.info(f"ID {id} returned an error from the API")
        logger.warning(f"ID {id} returned an error from the API")


def getCitation(citation):
    cite = {"@type": "ScholarlyArticle"}
    if citation.get("journal_abbrev"):
        cite["journalNameAbbrev"] = citation["journal_abbrev"]
    if title := citation.get("title"):
        cite["name"] = title

    if authors := citation.get("rcsb_authors"):
        cite["author"] = [{"@type": "Person", "name": author} for author in authors]
    if ("page_first" in citation.keys()) & ("page_last" in citation.keys()):
        cite["pagination"] = f"{citation['page_first']} - {citation['page_last']}"
    if "journal_volume" in citation.keys():
        cite["volumeNumber"] = citation["journal_volume"]
    if "year" in citation.keys():
        cite["datePublished"] = str(citation["year"])
    if (doi := str(citation.get("pdbx_database_id_DOI") or "").strip()).startswith("10."):
        cite["doi"] = doi
    # The API gives the PMID as a number.
    if (pmid := str(citation.get("pdbx_database_id_PubMed") or "").strip()).isdigit() and int(pmid) > 0:
        cite["pmid"] = pmid
    return cite


def getCitations(citations):
    """The entry's citations, without "To Be Published" placeholders that have no DOI or PMID."""
    cites = []
    for citation in citations:
        cite = getCitation(citation)
        placeholder = str(citation.get("journal_abbrev") or "").strip().rstrip(".").casefold() == "to be published"
        if placeholder and not (cite.get("doi") or cite.get("pmid")):
            continue
        cites.append(cite)
    return cites


def getAuthors(raw_data):
    """The entry's authors, with ORCIDs. A structural genomics center listed as an author is an Organization."""
    centers = {
        str(project.get(key) or "").strip().casefold()
        for project in raw_data.get("pdbx_SG_project", [])
        for key in ("full_name_of_center", "initial_of_center")
    } - {""}
    authors = []
    for audit_author in raw_data.get("audit_author", []):
        if not (name := str(audit_author.get("name") or "").strip()):
            continue
        # As in "Seattle Structural Genomics Center for Infectious Disease (SSGCID)".
        match = re.fullmatch(r"(.*?)\s*\(([^()]*)\)", name)
        if name.casefold() in centers or (match and {match[1].casefold(), match[2].casefold()} & centers):
            authors.append({"@type": "Organization", "name": name})
            continue
        author = {"@type": "Person", "name": name}
        if ORCID.fullmatch(orcid := str(audit_author.get("identifier_ORCID") or "").strip()):
            author["identifier"] = orcid
            author["url"] = f"https://orcid.org/{orcid}"
        authors.append(author)
    return authors


def getStructuralGenomicsFunding(raw_data, funding_list):
    """NIAID funding for an entry from a NIAID structural genomics center, when no funder named is NIAID.

    Many of these entries list no funding of their own.
    """
    niaid_center = any(
        project.get("initial_of_center") in NIAID_SG_CENTERS
        or str(project.get("project_name") or "").startswith("NIAID")
        for project in raw_data.get("pdbx_SG_project", [])
    )
    if not niaid_center:
        return None
    if any("allergy and infectious" in grant["funder"]["name"].casefold() for grant in funding_list):
        return None
    return {"@type": "MonetaryGrant", "funder": {"@type": "Organization", "name": NIAID}}


def _related_entry(database, accession):
    catalog, url = RELATED_DATABASES[database]
    # A CreativeWork reference, as other sources link records in another repository.
    return {
        "@type": "CreativeWork",
        "identifier": accession,
        "url": url.format(accession),
        "includedInDataCatalog": dict(catalog),
    }


def getRelatedEntries(raw_data):
    """Related PDB, EMDB and BMRB entries, from the related-entry list and the external references."""
    own_id = raw_data["rcsb_id"].upper()
    related = {}
    for entry in raw_data.get("pdbx_database_related", []):
        database, accession = entry.get("db_name"), str(entry.get("db_id") or "").strip()
        if database == "PDB":
            accession = accession.upper()
            if not PDB_ID.fullmatch(accession) or accession == own_id:
                continue
        if database not in RELATED_DATABASES or not accession:
            continue
        item = related.setdefault((database, accession), _related_entry(database, accession))
        if (content_type := entry.get("content_type")) and content_type != "unspecified":
            item["relationship"] = content_type
    for reference in raw_data.get("rcsb_external_references", []):
        database = RELATED_REFERENCE_TYPES.get(reference.get("type"))
        if database and (accession := str(reference.get("id") or "").strip()):
            related.setdefault((database, accession), _related_entry(database, accession))
    return list(related.values())


def getInitialModels(raw_data):
    """The PDB entries the structure was refined from."""
    own_id = raw_data["rcsb_id"].upper()
    accessions = [
        str(model.get("accession_code") or "").strip().upper()
        for model in raw_data.get("pdbx_initial_refinement_model", [])
        if model.get("source_name") == "PDB"
    ]
    return [
        _related_entry("PDB", accession)
        for accession in dict.fromkeys(accessions)
        if PDB_ID.fullmatch(accession) and accession != own_id
    ]


def getDepositGroups(raw_data):
    """The group depositions, such as a fragment screen, the entry belongs to."""
    groups = []
    for group in raw_data.get("pdbx_deposit_group", []):
        if group_id := str(group.get("group_id") or "").strip():
            item = {
                "@type": "CreativeWork",
                "identifier": group_id,
                "url": f"https://www.rcsb.org/groups/summary/entry/{group_id}",
            }
            if title := str(group.get("group_title") or "").strip():
                item["name"] = title
            groups.append(item)
    return groups


def getFunding(funding):
    if name := funding.get("funding_organization"):
        # Clean up NIH funder names
        cleaned_name = name

        # Remove "National Institutes of Health/" prefix
        if cleaned_name.startswith("National Institutes of Health/"):
            cleaned_name = cleaned_name.replace("National Institutes of Health/", "")

        # Remove "NIH/" from within parentheses but keep the parentheses and acronym
        cleaned_name = re.sub(r'\(NIH/([^)]*)\)', r'(\1)', cleaned_name)

        funder = {"@type": "Organization", "name": cleaned_name.strip()}
        obj = {"@type": "MonetaryGrant", "funder": funder}
        if "grant_number" in funding.keys():
            obj["identifier"] = funding["grant_number"]
        return obj
    else:
        return None


def getRawData(raw_data):
    """The raw data the structure was solved from (IRRMC and SBGrid DOIs), as isBasedOn entries."""
    entries = []
    for reference in raw_data.get("rcsb_external_references", []):
        if reference.get("type") not in RAW_DATA_REFERENCES or not (link := reference.get("link")):
            continue
        name, catalog = RAW_DATA_REFERENCES[reference["type"]]
        entry = {"@type": "CreativeWork", "name": name, "url": link, "includedInDataCatalog": dict(catalog)}
        if identifier := str(reference.get("id") or "").strip():
            entry["identifier"] = identifier
        entries.append(entry)
    return entries


def _initials_first(author):
    """"Casasnovas, J.M." -> "J.M. Casasnovas"; an organization's name is left as it is."""
    family, _, given = str(author).partition(", ")
    return f"{given.strip()} {family.strip()}" if given.strip() else str(author).strip()


def getCreditText(raw_data, pdb_database, entry_doi):
    """How RCSB asks for the entry to be cited (https://www.rcsb.org/pages/policies#References).

    With a published primary citation: "PDB ID: pdb_00001ema M. Ormo, ..., <title> (1996)
    Science 273: 1392-1395 https://doi.org/<paper DOI>". Without one: "PDB ID:
    pdb_00001ci0 | 1ci0 (deposited 1999-04-06) <deposition authors>, <title> (1999)
    https://doi.org/<entry DOI>".
    """
    rcsb_id = raw_data["rcsb_id"]
    extended_id = pdb_database.get("pdbx_database_accession") or f"pdb_0000{rcsb_id.lower()}"
    primary = next((c for c in raw_data.get("citation", []) if c.get("id") == "primary"), {})
    journal = str(primary.get("rcsb_journal_abbrev") or primary.get("journal_abbrev") or "").strip()
    title = str(primary.get("title") or raw_data.get("struct", {}).get("title") or "").strip().rstrip(".")

    if journal and journal.casefold() != "to be published" and primary.get("year"):
        authors = ", ".join(_initials_first(author) for author in primary.get("rcsb_authors") or [])
        reference = f"{journal} {primary['journal_volume']}" if primary.get("journal_volume") else journal
        first, last = primary.get("page_first"), primary.get("page_last")
        if first:
            reference += f": {first}-{last}" if last and last != first else f": {first}"
        text = f"PDB ID: {extended_id} {authors + ', ' if authors else ''}{title} ({primary['year']}) {reference}"
        if (doi := str(primary.get("pdbx_database_id_DOI") or "").strip()).startswith("10."):
            text += f" https://doi.org/{doi}"
        return text

    # Without a publication RCSB cites the entry's own title.
    title = str(raw_data.get("struct", {}).get("title") or title).strip().rstrip(".")
    deposited = str(raw_data.get("rcsb_accession_info", {}).get("deposit_date") or "")[:10]
    if not deposited:
        return None
    authors = ", ".join(
        _initials_first(author["name"]) for author in raw_data.get("audit_author", []) if author.get("name")
    )
    return (
        f"PDB ID: {extended_id} | {rcsb_id.lower()} (deposited {deposited}) "
        f"{authors + ', ' if authors else ''}{title} ({deposited[:4]}) https://doi.org/{entry_doi}"
    )


def getSample(raw_data):
    """The specimen the structure was determined from, as a Sample.

    sampleState follows the experimental method (crystalline, vitrified or in
    solution); an EM specimen gives its concentration (mg/mL), aggregation state
    and preparation; a crystal gives its growth method.
    """
    sample = {"@type": "Sample"}

    states = [state for exptl in raw_data.get("exptl", []) for state in SAMPLE_STATES.get(exptl.get("method"), ())]
    if raw_data.get("exptl_crystal"):
        states.append("crystalline")
    specimens = [specimen for specimen in raw_data.get("em_specimen") or [] if isinstance(specimen, dict)]
    if any(str(specimen.get("vitrification_applied") or "").upper() == "YES" for specimen in specimens):
        states.append("vitrified")
    if states:
        sample["sampleState"] = list(dict.fromkeys(states))

    # em_specimen.concentration is in mg/mL.
    quantities = [
        {"@type": "QuantitativeValue", "value": specimen["concentration"], "unitText": "mg/mL"}
        for specimen in specimens
        if isinstance(specimen.get("concentration"), (int, float)) and specimen["concentration"] > 0
    ]
    if quantities:
        sample["sampleQuantity"] = quantities[0] if len(quantities) == 1 else quantities

    experiments = raw_data.get("em_experiment") or []
    for experiment in experiments if isinstance(experiments, list) else [experiments]:
        if state := str(experiment.get("aggregation_state") or "").strip():
            sample["sampleType"] = {"@type": "DefinedTerm", "name": AGGREGATION_STATES.get(state, state.lower())}

    # Specimen preparation: how the crystals were grown, or what was done to the EM specimen.
    processes = [str(grow.get("method") or "").strip().lower() for grow in raw_data.get("exptl_crystal_grow") or []]
    processes += [
        process
        for specimen in specimens
        for flag, process in EM_SPECIMEN_PROCESSES
        if str(specimen.get(flag) or "").upper() == "YES"
    ]
    if processes := list(dict.fromkeys(process for process in processes if process)):
        sample["sampleProcess"] = processes

    return sample if len(sample) > 1 else None


def getMolecules(summary):
    """The names of the entry's protein, DNA and RNA molecules, from its search summary.

    The summary names the molecules of entries with up to five; larger complexes get
    only counts. DNA and RNA named only by their sequence or length are left out.
    """
    names = [*(summary.get("proteinChains") or [])]
    names += [name for name in summary.get("nucleicAcidChains") or [] if not NUCLEIC_ACID_PLACEHOLDER.search(name)]
    molecules = {}
    for name in names:
        if name := " ".join(str(name).split()):
            molecules.setdefault(name.casefold(), name)
    return list(molecules.values())


def getKeywords(result):
    keys = []
    if "pdbx_keywords" in result["struct_keywords"].keys():
        keys.extend(result["struct_keywords"]["pdbx_keywords"].split(","))
    if "text" in result["struct_keywords"].keys():
        keys.extend(result["struct_keywords"]["text"].split(","))

    keys = [key.strip() for key in keys]
    return list(set(keys))


if __name__ == "__main__":
    import json

    with open("d.json", "w") as d:
        docs = parse()
        for count, m in enumerate(docs, start=1):  # Start counting at 1
            json.dump(m, d)
            d.write("\n")
