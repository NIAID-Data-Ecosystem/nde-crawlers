import datetime
import http.client
import logging
import re
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from typing import Any, Dict, Generator, Optional

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("bioproject-parser")

BIOPROJECT_XML_URL = "https://ftp.ncbi.nlm.nih.gov/bioproject/bioproject.xml"
BIOPROJECT_XML_PATH = "bioproject.xml"
BIOPROJECT_SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/bioproject/summary.txt"

EUTILS_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/{}.fcgi"
# NCBI asks a client of its E-utilities to name itself; these are the names the SRA crawler gives.
EUTILS_PARAMS = {"db": "bioproject", "retmode": "xml", "tool": "nde-crawlers", "email": "nde@scripps.edu"}
# Without an API key NCBI allows three requests a second.
EUTILS_DELAY = 0.5
# Seconds to wait before each repeat of a failed request. A refusal for asking too fast is over
# in seconds; an outage of an NCBI service has lasted hours, so the repeats take about six.
EUTILS_WAITS = (2, 10, 60) + (600,) * 36
# The ids asked of one search, which NCBI may answer with fewer, and the projects of one fetch.
ESEARCH_PAGE = 100000
EFETCH_BATCH = 200
# How often the list of public projects is read before a list that does not add up fails the crawl.
ESEARCH_READS = 3

CATALOG = {"@type": "DataCatalog", "name": "NCBI BioProject", "url": "https://www.ncbi.nlm.nih.gov/bioproject/"}
PROJECT_URL = "https://www.ncbi.nlm.nih.gov/bioproject/{}"
DBGAP_CATALOG = {
    "@type": "DataCatalog",
    "name": "NCBI Database of Genotypes and Phenotypes (NCBI dbGaP)",
    "url": "https://www.ncbi.nlm.nih.gov/gap/",
}
DBGAP_URL = "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id={}"
DATE = re.compile(r"\d{4}-\d{2}-\d{2}")
# What submitters, mostly through DDBJ, put in a grant field they had nothing for.
PLACEHOLDERS = {"missing", "none", "n/a", "na", "not applicable", "not available", "not provided", "unknown", "-"}
# The yes/no relevance flags, as keywords.
RELEVANCE_KEYWORDS = {
    "Agricultural": "agricultural",
    "Medical": "medical",
    "Industrial": "industrial",
    "Environmental": "environmental",
    "Evolution": "evolution",
    "ModelOrganism": "model organism",
}
# An umbrella project lists its members, which also point back to it with isPartOf.
# Members also link their organism overview (TopSingle) project, so only umbrella
# (TopAdmin) links are used. The list is capped: PRJNA28331 has ~3k members.
MAX_PARTS = 1000

# Global variable to cache summary data
_summary_data_cache = None


def _text(value):
    """`value` stripped, or None when it is empty or a placeholder such as "missing"."""
    value = (value or "").strip()
    return value if value and value.casefold() not in PLACEHOLDERS else None


def _date(value):
    """The YYYY-MM-DD date that starts an XML date or dateTime, or None."""
    value = (value or "").strip()[:10]
    return value if DATE.fullmatch(value) else None


def _compared(text):
    """A project's title or name as the two are compared: lower case, no punctuation, single spaces."""
    return " ".join(re.sub(r"[^\w\s]", "", text.casefold()).split())


def _project_name(title, name):
    """A record name from a project's Title and Name, which often repeat each other (#335)."""
    title_words, name_words = _compared(title), _compared(name)
    if not name_words or title_words == name_words:
        return title or name
    if not title_words:
        return name
    # One that holds the other as whole words says everything the other does.
    if f" {name_words} " in f" {title_words} ":
        return title
    if f" {title_words} " in f" {name_words} ":
        return name
    return f"{title.rstrip('.')}. {name}"


def _project_reference(accession):
    """Another BioProject, in the shape SRA and GEO records use to point at BioProjects."""
    return {
        "@type": "CreativeWork",
        "identifier": accession,
        "url": PROJECT_URL.format(accession),
        "includedInDataCatalog": dict(CATALOG),
    }


def load_summary_data() -> Dict[str, Dict[str, str]]:
    """Load summary data as a lookup table for enrichment."""
    global _summary_data_cache

    if _summary_data_cache is not None:
        return _summary_data_cache

    logger.info("Loading BioProject summary data from %s", BIOPROJECT_SUMMARY_URL)
    summary_data = {}

    try:
        with urllib.request.urlopen(BIOPROJECT_SUMMARY_URL) as response:
            lines = response.read().decode("utf-8").splitlines()

        # Skip header line
        for line in lines[1:]:
            parts = line.split("\t")
            if len(parts) >= 7:
                accession = parts[2]  # Project Accession
                summary_data[accession] = {
                    "organism_name": parts[0],
                    "taxid": parts[1],
                    "project_id": parts[3],
                    "project_type": parts[4],
                    "data_type": parts[5],
                    "date": parts[6],
                }

        logger.info("Loaded summary data for %d BioProject records", len(summary_data))
        _summary_data_cache = summary_data
        return summary_data

    except Exception as e:
        logger.warning("Failed to load summary data: %s", e)
        return {}


def enrich_with_summary_data(output: Dict[str, Any], accession: str, summary_data: Dict[str, Dict[str, str]]) -> None:
    """Enrich output with summary data if available and fields are missing."""
    if not accession or accession not in summary_data:
        return

    summary = summary_data[accession]
    enriched_fields = []

    # Fill in missing organism/species data
    if "species" not in output and summary.get("organism_name") and summary.get("taxid"):
        output["species"] = {
            "@type": "DefinedTerm",
            "name": summary["organism_name"],
            "identifier": f"NCBITaxon:{summary['taxid']}",
        }
        enriched_fields.append("species")

    # Fill in missing measurement technique from project type
    if "measurementTechnique" not in output and summary.get("project_type"):
        project_type = summary["project_type"].lstrip("e").strip()
        if project_type and project_type != "Primary submission":
            output["measurementTechnique"] = {"@type": "DefinedTerm", "name": project_type}
            enriched_fields.append("measurementTechnique")

    # Fill in missing variable measured from data type
    if "variableMeasured" not in output and summary.get("data_type"):
        data_type = summary["data_type"].strip()
        if data_type:
            output["variableMeasured"] = {"@type": "DefinedTerm", "name": data_type}
            enriched_fields.append("variableMeasured")

    # Fill in missing creation date
    if "datePublished" not in output and summary.get("date"):
        try:
            # Convert YYYY/MM/DD to YYYY-MM-DD
            date_str = summary["date"].replace("/", "-")
            # Validate the date format
            datetime.datetime.strptime(date_str, "%Y-%m-%d")
            output["datePublished"] = date_str
            enriched_fields.append("datePublished")
        except ValueError:
            pass  # Skip invalid dates

    if enriched_fields:
        logger.debug("Enriched %s with fields: %s", accession, ", ".join(enriched_fields))


def download_bioproject_xml():
    """Download the BioProject XML file from NCBI FTP."""
    logger.info("Downloading BioProject XML from %s", BIOPROJECT_XML_URL)
    urllib.request.urlretrieve(BIOPROJECT_XML_URL, BIOPROJECT_XML_PATH)
    logger.info("Downloaded BioProject XML file to %s", BIOPROJECT_XML_PATH)


def get_ids():
    """Get iterator for parsing BioProject XML."""
    logger.info("Streaming records from BioProject XML")
    return ET.iterparse(BIOPROJECT_XML_PATH, events=("end",))


def parse_package(package: ET.Element, summary_data: Dict[str, Dict[str, str]]) -> Optional[Dict[str, Any]]:
    """Map one bulk-dump <Package> to an NDE Dataset, or None when it holds no project.

    A package's outer <Project> holds the project itself (an inner <Project>),
    its <Submission> (dates, submitting organization, access) and its <ProjectLinks>.
    E-utilities serve a project as a <DocumentSummary> that holds the same three.
    """
    project = package if package.tag == "DocumentSummary" else package.find("Project")
    project_elem = project.find("Project") if project is not None else None
    if project_elem is None:
        return None
    # Organism overview projects (29,953 in the 2026-12 dump) only group an organism's
    # projects: NCBI's search doesn't list them and their pages say little, so they
    # aren't records of their own.
    if project_elem.find("ProjectType/ProjectTypeTopSingleOrganism") is not None:
        return None
    submission = project.find("Submission")

    output = {
        "@type": "Dataset",
        "includedInDataCatalog": {**CATALOG, "versionDate": datetime.date.today().isoformat()},
    }

    # Extract accession and build identifiers
    archive_id = project_elem.find(".//ProjectID/ArchiveID")
    accession = archive_id.get("accession") if archive_id is not None else None

    if accession:
        output["identifier"] = accession
        output["_id"] = f"{accession}"
        output["url"] = PROJECT_URL.format(accession)
        output["includedInDataCatalog"]["archivedAt"] = output["url"]

    title = (project_elem.findtext(".//ProjectDescr/Title") or "").strip()
    name = (project_elem.findtext(".//ProjectDescr/Name") or "").strip()
    if project_name := _project_name(title, name):
        output["name"] = project_name

    # Extract description
    if desc := project_elem.findtext(".//ProjectDescr/Description"):
        # Clean up HTML tags and formatting
        cleaned_desc = desc.strip()
        # Remove HTML tags
        cleaned_desc = re.sub(r"<[^>]+>", "", cleaned_desc)
        # Replace multiple whitespace with single space
        cleaned_desc = re.sub(r"\s+", " ", cleaned_desc)
        # Remove carriage returns and line feeds
        cleaned_desc = cleaned_desc.replace("\r", "").replace("\n", " ")
        # Final cleanup of extra spaces
        cleaned_desc = cleaned_desc.strip()

        if cleaned_desc:
            output["description"] = cleaned_desc

    # Dates: registration, release and last update. A project is published at the
    # later of its registration and release dates: a held project is released after
    # it is registered, and the oldest genome projects were registered in 2003 for
    # data released years before. NCBI's summary.txt dates projects the same way.
    submitted = _date(submission.get("submitted")) if submission is not None else None
    if submitted:
        output["dateCreated"] = submitted
    released = _date(project_elem.findtext(".//ProjectDescr/ProjectReleaseDate"))
    if published := max(filter(None, (submitted, released)), default=None):
        output["datePublished"] = published
    if submission is not None and (last_update := _date(submission.get("last_update"))):
        output["dateModified"] = last_update

    # Extract data types (variableMeasured)
    # Priority: ProjectDataTypeSet.DataType > IntendedDataTypeSet.DataType > Objectives.Data.@data_type
    data_types = [dt.text.strip() for dt in project_elem.findall(".//ProjectDataTypeSet/DataType") if dt.text]

    # Fallback to IntendedDataTypeSet.DataType
    if not data_types:
        data_types = [dt.text.strip() for dt in project_elem.findall(".//IntendedDataTypeSet/DataType") if dt.text]

    # Final fallback to Objectives.Data.@data_type
    if not data_types:
        data_types = [
            dt.get("data_type").lstrip("e").strip()
            for dt in project_elem.findall(".//Objectives/Data")
            if dt.get("data_type")
        ]

    if data_types := list(dict.fromkeys(dt for dt in data_types if dt)):
        variable_measured = [{"@type": "DefinedTerm", "name": dt} for dt in data_types]
        output["variableMeasured"] = variable_measured if len(variable_measured) > 1 else variable_measured[0]

    # Extract measurement technique
    method = project_elem.find(".//ProjectTypeSubmission/Method")
    if method is not None:
        if method_type := method.get("method_type"):
            output["measurementTechnique"] = {"@type": "DefinedTerm", "name": method_type.lstrip("e")}

    # Extract species/organism information. Umbrella projects name their
    # organism directly under the project type.
    organism = project_elem.find(".//ProjectTypeSubmission/Target/Organism")
    if organism is None:
        organism = project_elem.find("ProjectType/*/Organism")
    if organism is not None:
        species = {"@type": "DefinedTerm"}
        # species="-1" marks an organism without a species-level taxon.
        if taxid := next(
            (t.strip() for t in (organism.get("taxID"), organism.get("species")) if t and t.strip().isdigit()), None
        ):
            species["identifier"] = f"NCBITaxon:{taxid}"
        if org_name := (organism.findtext("OrganismName") or "").strip():
            species["name"] = org_name
        if len(species) > 1:
            output["species"] = species

    # Extract funding information - handle multiple grants
    grants = project_elem.findall(".//ProjectDescr/Grant")
    funding_list = []
    for grant in grants:
        funding = {"@type": "MonetaryGrant"}
        if grant_id := _text(grant.get("GrantId")):
            funding["identifier"] = grant_id
        if gtitle := _text(grant.findtext("Title")):
            funding["name"] = gtitle

        agency = grant.find("Agency")
        if agency is not None:
            funder = {"@type": "Organization"}
            abbr = _text(agency.get("abbr"))
            if agency_name := _text(agency.text) or abbr:
                funder["name"] = agency_name
            if abbr and abbr != agency_name:
                funder["alternateName"] = abbr
            if len(funder) > 1:
                funding["funder"] = funder

        if len(funding) > 1:
            funding_list.append(funding)

    if funding_list:
        # If only one grant, store as single object; if multiple, store as array
        output["funding"] = funding_list[0] if len(funding_list) == 1 else funding_list

    # Extract authors
    author_list = []

    # Add PI from grants
    for grant in grants:
        pi = grant.find("PI")
        if pi is not None:
            pi_author = {"@type": "Person"}
            if given := pi.findtext("Given"):
                pi_author["givenName"] = given
            if last := pi.findtext("Last"):
                pi_author["familyName"] = last
            if affil := pi.get("affil"):
                pi_author["affiliation"] = {"@type": "Organization", "name": affil}
            if len(pi_author) > 1:  # More than just @type
                author_list.append(pi_author)

    # Also check Provider field for PI information
    target = project_elem.find(".//ProjectTypeSubmission/Target")
    if target is not None:
        provider = target.findtext("Provider")
        if provider and provider.startswith("PI:"):
            pi_author = {"@type": "Person", "name": provider.replace("PI:", "").strip()}
            author_list.append(pi_author)

    # Add the submitting organizations: the owner, and any participants.
    org_names = set()
    for org in submission.findall("Description/Organization") if submission is not None else []:
        name_elem = org.find("Name")
        org_name = (_text(name_elem.text) or _text(name_elem.get("abbr"))) if name_elem is not None else None
        if not org_name or org_name.casefold() in org_names:
            continue
        org_names.add(org_name.casefold())
        org_author = {"@type": "Organization", "name": org_name}
        if role := org.get("role"):
            org_author["role"] = role
        if org_url := _text(org.get("url")):
            org_author["url"] = org_url
        author_list.append(org_author)

    if author_list:
        output["author"] = author_list

    # Extract publications. DbType is a child element. The hub's citations stage
    # builds the citation of each PubMed id; a DOI or a publication without a
    # PubMed id becomes a citation of its own, which the hub swaps for the PubMed
    # citation when the DOI resolves to one.
    pmids, pmcs, citations = [], [], []
    for pub in project_elem.findall(".//ProjectDescr/Publication"):
        pub_id = (pub.get("id") or "").strip()
        db = (pub.findtext("DbType") or "").strip()
        if db == "ePubmed" and pub_id.isdigit():
            pmids.append(pub_id)
            continue
        if db == "ePMC" and pub_id:
            pmcs.append(pub_id if pub_id.upper().startswith("PMC") else f"PMC{pub_id}")
            continue
        citation = {"@type": "ScholarlyArticle"}
        if db == "eDOI" and (doi := re.sub(r"^(https?://(dx\.)?doi\.org/|doi:)", "", pub_id, flags=re.IGNORECASE)):
            citation["doi"] = doi
            citation["url"] = f"https://doi.org/{doi}"
        structured = pub.find("StructuredCitation")
        if structured is not None:
            if pub_title := (structured.findtext("Title") or "").strip():
                citation["name"] = pub_title
            if journal := (structured.findtext("Journal/JournalTitle") or "").strip():
                citation["journalName"] = journal
            authors = []
            for author in structured.findall("AuthorSet/Author/Name"):
                person = {"@type": "Person"}
                if first := (author.findtext("First") or "").strip():
                    person["givenName"] = first
                if last := (author.findtext("Last") or "").strip():
                    person["familyName"] = last
                if len(person) > 1:
                    person["name"] = " ".join(filter(None, (first, last)))
                    authors.append(person)
            if authors:
                citation["author"] = authors
        if pub_date := _date(pub.get("date")):
            citation["datePublished"] = pub_date
        # A publication known only by its date says nothing about the paper.
        if any(key in citation for key in ("doi", "name")):
            citations.append(citation)

    if pmids:
        output["pmids"] = ",".join(dict.fromkeys(pmids))
    if pmcs:
        output["pmcs"] = ",".join(dict.fromkeys(pmcs))
    if citations:
        output["citation"] = citations

    # Umbrella projects. In a link, ProjectIDRef is the member project and
    # Hierarchical/MemberID the umbrella it belongs to.
    members, umbrellas = [], []
    for link in project.findall("ProjectLinks/Link"):
        hierarchical = link.find("Hierarchical")
        if hierarchical is None or hierarchical.get("type") != "TopAdmin":
            continue
        ref, member_id = link.find("ProjectIDRef"), hierarchical.find("MemberID")
        member = ref.get("accession") if ref is not None else None
        umbrella = member_id.get("accession") if member_id is not None else None
        if not member or not umbrella or member == umbrella:
            continue
        if member == accession:
            umbrellas.append(umbrella)
        elif umbrella == accession:
            members.append(member)

    if umbrellas:
        output["isPartOf"] = [_project_reference(acc) for acc in dict.fromkeys(umbrellas)]
    if members := list(dict.fromkeys(members)):
        if len(members) > MAX_PARTS:
            logger.info("%s lists %d member projects, keeping the first %d", accession, len(members), MAX_PARTS)
        output["hasPart"] = [_project_reference(acc) for acc in members[:MAX_PARTS]]

    # Extract access conditions. Projects whose data are in dbGaP are controlled access.
    dbgap_studies = []
    for xref in project_elem.findall(".//ProjectDescr/ExternalLink/dbXREF"):
        if (xref.get("db") or "").casefold() == "dbgap" and (study := _text(xref.findtext("ID"))):
            dbgap_studies.append(study)
    if dbgap_studies := list(dict.fromkeys(dbgap_studies)):
        output["conditionsOfAccess"] = "Restricted"
        output["isRelatedTo"] = [
            {
                "@type": "CreativeWork",
                "identifier": study,
                "url": DBGAP_URL.format(study),
                "includedInDataCatalog": dict(DBGAP_CATALOG),
            }
            for study in dbgap_studies
        ]
    elif submission is not None and (submission.findtext("Description/Access") or "").strip().casefold() == "public":
        output["conditionsOfAccess"] = "Open"

    # Extract keywords from relevance and properties
    keywords = []

    # Relevance flags ("Medical": "yes" or "Yes")
    for flag in project_elem.findall(".//ProjectDescr/Relevance/*"):
        if flag.tag in RELEVANCE_KEYWORDS and (flag.text or "").strip().casefold() == "yes":
            keywords.append(RELEVANCE_KEYWORDS[flag.tag])

    # Sample scope as keyword
    target_elem = project_elem.find(".//ProjectTypeSubmission/Target")
    if target_elem is not None:
        sample_scope = target_elem.get("sample_scope")
        if sample_scope and sample_scope.strip():
            keywords.append(sample_scope.lstrip("e").strip().lower())

    if keywords:
        output["keywords"] = list(dict.fromkeys(keywords))

    # The organism's Phenotype/Disease is free text, often several diseases in one string
    # ("Infertility, infectious abortions, septicemia, meningitis"). It is kept, unindexed,
    # in `text`, which the hub's EXTRACT stage reads with the description for health conditions.
    diseases = [_text(disease.text) for disease in project_elem.findall(".//BiologicalProperties/Phenotype/Disease")]
    if diseases := list(dict.fromkeys(disease for disease in diseases if disease)):
        output["text"] = diseases

    # Enrich with summary data for any missing fields
    if accession and summary_data:
        enrich_with_summary_data(output, accession, summary_data)

    return output


def _eutils(utility, params, whole):
    """The XML that one of NCBI's E-utilities answers a POST of `params` with, asked for patiently.

    A request that NCBI refuses for now (429) or fails (5xx), or that gets no answer or one that
    is not `whole`, is repeated after each of EUTILS_WAITS; its last failure is raised.
    """
    data = urllib.parse.urlencode({**EUTILS_PARAMS, **params}).encode()
    for wait in (*EUTILS_WAITS, None):
        time.sleep(EUTILS_DELAY)
        try:
            with urllib.request.urlopen(EUTILS_URL.format(utility), data, timeout=300) as response:
                answer = ET.fromstring(response.read())
            if not whole(answer):
                raise ValueError(f"NCBI's {utility} gave an incomplete answer")
            return answer
        except (OSError, http.client.HTTPException, ET.ParseError, ValueError) as error:
            refused = isinstance(error, urllib.error.HTTPError) and error.code != 429 and error.code < 500
            if refused or wait is None:
                raise
            logger.warning("NCBI's %s failed (%s), asking again in %d s", utility, error, wait)
        time.sleep(wait)


def missing_projects(dumped: set, summary_data: Dict[str, Dict[str, str]]) -> Generator[Dict[str, Any], None, None]:
    """Yield the public projects that the bulk dump leaves out, fetched from NCBI's E-utilities.

    The dump lacked 8,474 of NCBI's 1,131,741 public projects on 2026-12-24, 6,653 of them
    registered in 2023 (PRJNA965110). Entrez lists every public project but the organism
    overviews; those it lists that are not among `dumped`, the ids of the dump's packages,
    are fetched and mapped as the dump's are. E-utilities serve a project's XML with runs of
    whitespace collapsed, so its text can differ by a doubled space from what the dump would hold.
    """

    def listed(result):
        # A search that failed inside NCBI can still be answered, with an error or a short list.
        return result.find("ERROR") is None and int(result.findtext("Count", "0")) > len(dumped) / 2

    # Entrez's list can change while its pages are read, so that they do not add up: it is then read again.
    for _ in range(ESEARCH_READS):
        ids = []
        while True:
            search = {"term": "all[filter]", "retstart": len(ids), "retmax": ESEARCH_PAGE}
            result = _eutils("esearch", search, listed)
            page = [uid.text for uid in result.iterfind("IdList/Id")]
            ids += page
            if not page or len(ids) >= int(result.findtext("Count")):
                break
        if len(set(ids)) == int(result.findtext("Count")):
            break
        logger.warning("Entrez listed %d of its %s projects, reading the list again", len(set(ids)), result.findtext("Count"))
    else:
        raise RuntimeError(f"Entrez listed {len(set(ids))} of its {result.findtext('Count')} projects")

    missing = [uid for uid in ids if uid not in dumped]
    logger.info("%d of the %d public projects in Entrez are not in the bulk dump", len(missing), len(ids))
    # A dump that lacks a tenth of the projects is broken, and fetching that many would take hours.
    if len(missing) > len(ids) / 10:
        raise RuntimeError(f"The bulk dump lacks {len(missing)} of the {len(ids)} public projects")
    count = 0
    for start in range(0, len(missing), EFETCH_BATCH):
        batch = missing[start : start + EFETCH_BATCH]
        # A whole answer holds one <DocumentSummary> for each id.
        records = _eutils(
            "efetch", {"id": ",".join(batch)}, lambda answer: len(answer.findall("DocumentSummary")) == len(batch)
        )
        for record in records.iterfind("DocumentSummary"):
            # The dump lists a project's links by the linked project's id, E-utilities in another order.
            if (links := record.find("ProjectLinks")) is not None:
                links[:] = sorted(
                    links, key=lambda link: [int(ref.get("id")) for ref in link.iter() if (ref.get("id") or "").isdigit()]
                )
            if (output := parse_package(record, summary_data)) is not None:
                count += 1
                yield output
    logger.info("Added %d of them from E-utilities", count)


def parse() -> Generator[Dict[str, Any], None, None]:
    """Parse BioProject XML and yield structured records, then those of the public projects it lacks."""
    # Download the XML file
    download_bioproject_xml()

    # Load summary data for enrichment
    summary_data = load_summary_data()

    context = get_ids()
    logger.info("Starting to parse BioProject XML")
    _, root = next(context)
    count = 0
    dumped = set()

    for event, elem in context:
        if elem.tag != "Package":
            continue

        if (archive_id := elem.find("Project/Project/ProjectID/ArchiveID")) is not None:
            dumped.add(archive_id.get("id"))
        output = parse_package(elem, summary_data)
        elem.clear()
        root.clear()
        if output is None:
            continue

        count += 1
        if count % 50 == 0:
            logger.info("Parsed %s records", count)
        yield output

    logger.info("Finished parsing %s BioProject records", count)

    yield from missing_projects(dumped, summary_data)
