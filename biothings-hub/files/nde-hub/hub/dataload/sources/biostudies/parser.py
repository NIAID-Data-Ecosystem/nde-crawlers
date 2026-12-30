import datetime
import re
from urllib.parse import quote

import dateutil
import requests
from utils.common import request
from utils.sex import extract_sex

try:
    from config import logger
except ImportError:
    import logging

    logger = logging.getLogger(__name__)


# Strip trailing "(common name)" annotations like "Homo sapiens (human)" so the
# downstream lookup keys on the canonical scientific name. Only matches when the
# parens contain lowercase words/spaces/hyphens — preserves abbreviations like
# "(SARS-CoV-2)" that are case-mixed.
_ORGANISM_COMMON_NAME_SUFFIX = re.compile(r"\s*\(([a-z][a-z \-/]*)\)\s*$")


def _clean_organism_name(value):
    if not isinstance(value, str):
        return value
    m = _ORGANISM_COMMON_NAME_SUFFIX.search(value)
    if m:
        return value[: m.start()].strip()
    return value

known_attributes = [
    "reviewtype",
    "template",
    "rootpath",
    "rembi_pagetab conversion script version",
]
known_section_attributes = [
    "organ",
    "peak identification",
    "software",
    "cell type",
    "dataset size (in gb)",
    "method",
]
known_subsection_types = [
    "specimen",
    "study component",
    "samples",
    "minseqe score",
    "image analysis",
    "miame score",
    "annotations",
    "sample",
    "additional data files",
]
missing_subattributes = {}
missing_attributes = {}

# Characteristic names, lower-cased with non-letters removed, and the aggregateElement field each fills.
SAMPLE_FIELDS = {
    "organismpart": "anatomicalStructure",
    "tissue": "anatomicalStructure",
    "primarysite": "anatomicalStructure",
    "celltype": "cellType",
    "developmentalstage": "developmentalStage",
    "modeltype": "sampleType",
}
SEX_KEYS = {"sex", "patientsex"}
# Age (ArrayExpress), Patient Age (CancerModels.org)
AGE_KEYS = {"age", "patientage"}
# "5 year", "10 days", "40 - 49", "0 - 23 months"; an ArrayExpress age without a unit is left out
AGE_VALUE = re.compile(
    r"(\d+(?:\.\d+)?)(?:\s*(?:-|to)\s*(\d+(?:\.\d+)?))?\s*(?:(year|month|week|day|hour)s?)?", re.IGNORECASE
)
EBI_TERMS_OF_USE = "https://www.ebi.ac.uk/about/terms-of-use/"
# link Type -> URL of the linked record
LINK_URLS = {
    "geo": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={}",
    "ena": "https://www.ebi.ac.uk/ena/browser/view/{}",
    "biostudies": "https://www.ebi.ac.uk/biostudies/studies/{}",
    "arrayexpress": "https://www.ebi.ac.uk/biostudies/studies/{}",
    "arrayexpress files": "https://www.ebi.ac.uk/biostudies/studies/{}",
    "gxa": "https://www.ebi.ac.uk/gxa/experiments/{}",
    "epirr": "https://www.ebi.ac.uk/epirr/epigenomes/{}",
    "biomodels.db": "https://www.ebi.ac.uk/biomodels/{}",
    "doi": "https://doi.org/{}",
}
DOI_PREFIX = re.compile(r"^(?:doi:\s*|https?://(?:dx\.)?doi\.org/)", re.IGNORECASE)
# Disease (ArrayExpress), Histology (CancerModels.org), Cancer type (EurocanPlatform)
CONDITION_KEYS = {"disease", "histology", "cancertype"}
# Sections whose attributes describe the samples
SAMPLE_SECTION_TYPES = {"source characteristics", "patient / tumour metadata"}
CONTROL_CONDITIONS = {"normal", "healthy", "control", "healthy control"}
PLACEHOLDER_VALUES = {
    "not available",
    "not applicable",
    "not specified",
    "not provided",
    "not collected",
    "none",
    "unknown",
    "n/a",
    "na",
    "missing",
}


def _items(value):
    """Entries of a PageTab list; a nested list is a table of entries."""
    for item in value or []:
        if isinstance(item, list):
            yield from _items(item)
        elif isinstance(item, dict):
            yield item


def _sections(section):
    """The section and every subsection under it."""
    yield section
    for subsection in _items(section.get("subsections")):
        yield from _sections(subsection)


def _format_size(size):
    """A byte count as text with a decimal unit, e.g. 1754012023 -> "1.75 GB"."""
    for unit in ("bytes", "KB", "MB", "GB", "TB"):
        if size < 1000 or unit == "TB":
            break
        size /= 1000
    return f"{size} bytes" if unit == "bytes" else f"{size:.2f}".rstrip("0").rstrip(".") + f" {unit}"


def _add_term(output, field, name):
    if any(term.get("name", "").casefold() == name.casefold() for term in output.get(field, [])):
        return
    output.setdefault(field, []).append({"@type": "DefinedTerm", "name": name})


def _age(key, value):
    """An age as (low, high, unit), or None; CancerModels.org bins ages without a unit in years ("40 - 49")."""
    if not (match := AGE_VALUE.fullmatch(value)):
        return None
    low, high, unit = match.groups()
    if not unit and key != "patientage":
        return None
    low, high = float(low), float(high or low)
    if low > high:
        return None
    return low, high, f"{(unit or 'year').casefold()}s"


def _fix_encoding(value):
    """UTF-8 text that was read as Latin-1 ("Lars DÃ¶lken" -> "Lars Dölken"); other text as it is."""
    if "Ã" not in value and "Â" not in value:
        return value
    try:
        return value.encode("latin-1").decode("utf-8")
    except UnicodeError:
        return value


def _add_pmid(output, pmid):
    pmids = output["pmids"].split(",") if output.get("pmids") else []
    if pmid not in pmids:
        output["pmids"] = ",".join(pmids + [pmid])


def _link_type(link):
    for attribute in link.get("attributes") or []:
        if (attribute.get("name") or "").casefold() == "type":
            return (attribute.get("value") or "").casefold()
    return ""


def parse_publication(sub_accno, attributes, links, output):
    """A PMID goes to `pmids` and a DOI to a citation entry; the citations stage adds the rest from PubMed."""
    values = {}
    for attribute in attributes or []:
        if attribute.get("name") and isinstance(attribute.get("value"), str):
            values.setdefault(attribute["name"].casefold(), attribute["value"].strip())
    # ArrayExpress puts the PMID in the accno; BioModels in Accession, with Type "PubMed ID"
    pmids = [sub_accno, values.get("pubmed id"), values.get("pmid")]
    if values.get("type", "").casefold() == "pubmed id":
        pmids.append(values.get("accession"))
    dois = [values.get("doi")]
    for link in _items(links):
        link_type = _link_type(link)
        if link_type == "doi":
            dois.append(link.get("url"))
        elif link_type in ("pmid", "pubmed"):
            pmids.append(link.get("url"))

    doi = None
    for value in dois:
        value = DOI_PREFIX.sub("", (value or "").strip())
        if value.isdigit():
            # some ArrayExpress DOI attributes hold the PMID
            pmids.append(value)
        elif value.startswith("10.") and not doi:
            doi = value
    pmid = next((value.strip() for value in pmids if value and value.strip().isdigit()), None)

    if pmid:
        _add_pmid(output, pmid)
    if doi:
        citation = {"@type": "ScholarlyArticle", "doi": doi}
        if pmid:
            citation["pmid"] = pmid
        if title := values.get("title"):
            citation["name"] = title
        output.setdefault("citation", []).append(citation)


def parse_links(links, accno, collection, output):
    """Study links: related records get a URL from their Type; PubMed links go to pmids, taxonomy links to species."""
    for link in _items(links):
        if not isinstance(value := link.get("url"), str) or not (value := value.strip()):
            continue
        link_type = _link_type(link)
        name = next(
            (
                attribute.get("value")
                for attribute in link.get("attributes") or []
                if (attribute.get("name") or "").casefold() in ("description", "title") and attribute.get("value")
            ),
            None,
        )
        if link_type in ("pubmed", "pmid"):
            if value.isdigit():
                _add_pmid(output, value)
            continue
        if link_type == "taxonomy":
            if value.isdigit():
                named = {term.get("name", "").casefold(): term for term in output.get("species", [])}
                species = named.get((name or "").casefold())
                if not species:
                    species = {"@type": "DefinedTerm", **({"name": name} if name else {})}
                    output.setdefault("species", []).append(species)
                species["identifier"] = value
            continue
        # ArrayExpress studies link to their own Expression Atlas experiment
        if value == accno and link_type != "gxa":
            continue

        related = {"@type": "CreativeWork"}
        if re.match(r"(https?|ftp)://", value, re.IGNORECASE):
            related["url"] = value
        else:
            related["identifier"] = value
            if link_type == "ega":
                ega_path = "studies" if value.startswith("EGAS") else "datasets"
                related["url"] = f"https://ega-archive.org/{ega_path}/{value}"
            elif template := LINK_URLS.get(link_type):
                related["url"] = template.format(value)
            elif value.startswith("10."):
                related["url"] = f"https://doi.org/{value}"
            elif collection == "biomodels":
                # ontology annotations of the model (CHEBI, SBO, PR, GO, ...), not related records
                continue
        if name:
            related["name"] = name
        if any(entry.get("url") == related.get("url") for entry in output.get("isRelatedTo", []) if related.get("url")):
            continue
        output.setdefault("isRelatedTo", []).append(related)


def parse_nested(section, accno, output):
    """Files, experimental factors and sample characteristics at any depth of the study section."""
    element = {}
    sample_count = None
    # unit -> [lowest, highest] age
    ages = {}
    for subsection in _sections(section):
        for file in _items(subsection.get("files")):
            if path := file.get("path"):
                download = {
                    "@type": "DataDownload",
                    "contentUrl": f"https://www.ebi.ac.uk/biostudies/files/{accno}/{quote(path)}",
                }
                if isinstance(size := file.get("size"), int) and size > 0:
                    download["contentSize"] = _format_size(size)
                output.setdefault("distribution", []).append(download)

        section_type = (subsection.get("type") or "").casefold()
        for attribute in subsection.get("attributes") or []:
            value = attribute.get("value")
            if not attribute.get("name") or not isinstance(value, str) or not value.strip():
                continue
            value = value.strip()
            # "... 3 other values": the API lists the first 15 values of a characteristic
            if value.startswith("... ") or value.casefold() in PLACEHOLDER_VALUES:
                continue
            key = re.sub(r"[^a-z]", "", attribute["name"].casefold())
            describes_samples = section_type in SAMPLE_SECTION_TYPES or subsection is section
            if section_type == "samples":
                if key == "experimentalfactors":
                    valquals = attribute.get("valqual") or []
                    term_name = next((q.get("value") for q in valquals if q.get("name") == "TermName"), None)
                    _add_term(output, "variableMeasured", term_name or value)
                elif key == "samplecount" and value.isdigit():
                    sample_count = int(value)
            elif key in CONDITION_KEYS and (describes_samples or section_type == "experimental factors"):
                if value.casefold() not in CONTROL_CONDITIONS:
                    _add_term(output, "healthCondition", value)
            elif describes_samples and key in SEX_KEYS:
                if sex := extract_sex(value):
                    sexes = sex if isinstance(sex, list) else [sex]
                    element["sex"] = list(dict.fromkeys(element.get("sex", []) + sexes))
            elif describes_samples and (field := SAMPLE_FIELDS.get(key)):
                _add_term(element, field, value)
            # Source Characteristics lists at most 15 values; its Characteristics Table rows can hold more
            elif key in AGE_KEYS and (describes_samples or section_type == "characteristics table"):
                if age := _age(key, value):
                    low, high, unit = age
                    bounds = ages.setdefault(unit, [low, high])
                    bounds[:] = [min(bounds[0], low), max(bounds[1], high)]
            elif section_type == "image acquisition" and key == "imaginginstrument":
                _add_term(element, "instrument", value)

    for unit, bounds in ages.items():
        low, high = (int(n) if n.is_integer() else n for n in bounds)
        amount = {"value": low} if low == high else {"minValue": low, "maxValue": high}
        element.setdefault("developmentalStage", []).append({"@type": "QuantitativeValue", **amount, "unitText": unit})

    if element or sample_count:
        sample = {"@type": "SampleCollection"}
        if element:
            sample["aggregateElement"] = {"@type": "Sample", **element}
        if sample_count:
            sample["numberOfItems"] = {"@type": "QuantitativeValue", "value": sample_count, "unitText": "sample"}
        output["sample"] = sample


def parse_file(doc, accno):
    global missing_attributes
    global missing_subattributes
    global known_attributes
    global known_section_attributes
    global known_subsection_types

    if doc.get("accno"):
        accno = doc.get("accno")

    accno = (accno or "").strip()
    collection = None
    if accno.upper().startswith("E-"):
        landing_url = f"https://www.ebi.ac.uk/biostudies/arrayexpress/studies/{accno}"
    else:
        landing_url = f"https://www.ebi.ac.uk/biostudies/studies/{accno}"

    try:
        output = {
            "_id": f"{accno.casefold()}",
            "url": landing_url,
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "BioStudies",
                "url": "https://www.ebi.ac.uk/biostudies/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": landing_url,
            },
            "@type": "Dataset",
        }

        pattern = re.compile(r"annotations \d+")
        subsection_pattern = re.compile(r"figure \d+")

        # handle attributes
        if attributes := doc.pop("attributes", None):
            for attribute in attributes:
                key = attribute.pop("name").casefold()
                if not (value := attribute.pop("value", None)):
                    continue

                if key == "attachto":
                    collection = value.casefold().replace(" ", "").strip().strip("/")
                    attachto_url = f"https://www.ebi.ac.uk/biostudies/{collection}/studies/{accno}"

                    output["url"] = attachto_url
                    output["includedInDataCatalog"]["archivedAt"] = attachto_url
                    output["includedInDataCatalog"]["dataset"] = output["url"]
                elif key == "releasedate":
                    output["datePublished"] = dateutil.parser.parse(value, ignoretz=True).date().isoformat()
                elif key == "doi":
                    output["doi"] = value
                elif key == "title":
                    output["name"] = value
                elif key in known_attributes:
                    pass
                else:
                    if key not in missing_attributes:
                        missing_attributes[key] = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
                if attribute:
                    logger.info(
                        f"This attribute has something other than name/value pair. name: {key}, url: https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
                    )

        if doc.get("section"):
            parse_nested(doc["section"], accno, output)
            doc["section"].pop("type", None)
            doc["section"].pop("accno", None)
            if section_attributes := doc["section"].pop("attributes", None):
                for attribute in section_attributes:
                    key = attribute.pop("name").casefold()
                    try:
                        attribute.get("value")
                    except Exception:
                        logger.info(
                            f"This value is a list url: https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
                        )
                    if not (value := attribute.pop("value", None)):
                        continue
                    if key == "title":
                        output["name"] = value
                    elif (
                        key == "abstract"
                        or key == "description"
                        or key == "acknowledgements"
                        or key == "funding statement"
                    ):
                        output["description"] = (
                            output["description"] + "\n\n" + value if output.get("description") else value
                        )
                    elif key == "keywords" or key == "keyword":
                        if output.get("keywords"):
                            output["keywords"].append(value)
                        else:
                            output["keywords"] = [value]
                    elif key == "license":
                        output["license"] = value
                        if valquals := attribute.get("valqual"):
                            for valqual in valquals:
                                if valqual.get("name").casefold() == "url":
                                    output["license"] = valqual.get("value")
                                else:
                                    logger.info(
                                        f"valqual has something thats not just url https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
                                    )
                        attribute.pop("valqual", None)
                    elif key == "organism":
                        species = {"@type": "DefinedTerm", "name": _clean_organism_name(value)}
                        if output.get("species"):
                            output["species"].append(species)
                        else:
                            output["species"] = [species]
                    elif key == "method" or key == "study type" or key == "experimental design":
                        attribute.pop("valqual", None)
                        mt = {"@type": "DefinedTerm", "name": value}
                        if output.get("measurementTechnique"):
                            output["measurementTechnique"].append(mt)
                        else:
                            output["measurementTechnique"] = [mt]
                    elif key == "experimental factor":
                        _add_term(output, "variableMeasured", value)
                    elif key in known_section_attributes or pattern.match(key):
                        pass
                    else:
                        if key not in missing_attributes:
                            missing_attributes[key] = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
                    if attribute:
                        logger.info(
                            f"This attribute has something other than name/value pair. name: {key}, url: https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
                        )
            if links := doc["section"].pop("links", None):
                parse_links(links, accno, collection, output)

            if subsections := doc["section"].pop("subsections", None):
                # tables (nested lists) hold Protocols, and CancerModels.org Publications
                for subsection in _items(subsections):
                    if isinstance(subsection, dict):
                        sub_accno = subsection.pop("accno", None)
                        if type := subsection.pop("type", None):
                            type = type.casefold()
                        else:
                            continue
                        attributes = subsection.pop("attributes", None)
                        if type == "author":
                            author = {"@type": "Person"}
                            if attributes:
                                for attribute in attributes:
                                    key = attribute.pop("name").casefold()
                                    if not (value := attribute.pop("value", None)):
                                        continue
                                    if key == "name":
                                        author["name"] = _fix_encoding(value)
                                    elif key == "orcid":
                                        author["identifier"] = value
                                    elif key == "affiliation":
                                        author["affiliation"] = {"@type": "Organization", "name": _fix_encoding(value)}
                                if output.get("author"):
                                    output["author"].append(author)
                                else:
                                    output["author"] = [author]
                        elif type == "organization" or type == "organisation":
                            if sub_accno and output.get("author"):
                                for author in output.get("author"):
                                    if author.get("affiliation") and author["affiliation"].get("name") == sub_accno:
                                        if attributes:
                                            for attribute in attributes:
                                                key = attribute.get("name").casefold()
                                                value = attribute.get("value")
                                                if key == "name":
                                                    author["affiliation"]["name"] = _fix_encoding(value)
                                                elif key == "rorid":
                                                    author["affiliation"]["identifier"] = value
                        elif type == "funding":
                            funding = {"@type": "MonetaryGrant"}
                            if attributes:
                                for attribute in attributes:
                                    key = attribute.pop("name").casefold()
                                    if not (value := attribute.pop("value", None)):
                                        continue
                                    if key == "agency":
                                        funding["funder"] = {"@type": "Organization", "name": value}
                                    elif key == "grant_id":
                                        funding["identifier"] = value
                                if output.get("funding"):
                                    output["funding"].append(funding)
                                else:
                                    output["funding"] = [funding]
                        elif type == "biosample":
                            if attributes:
                                for attribute in attributes:
                                    if attribute.get("name") and attribute.get("value"):
                                        key = attribute.pop("name").casefold()
                                        value = attribute.pop("value")
                                    else:
                                        continue
                                    if key == "organism":
                                        species = {"@type": "DefinedTerm", "name": _clean_organism_name(value)}
                                        if output.get("species"):
                                            output["species"].append(species)
                                        else:
                                            output["species"] = [species]
                                    elif key == "experimental variable" or key == "extrinsic variable":
                                        _add_term(output, "variableMeasured", value)
                        elif type == "image acquisition" or type == "assays and data":
                            if attributes:
                                for attribute in attributes:
                                    if attribute.get("name") and attribute.get("value"):
                                        key = attribute.pop("name").casefold()
                                        value = attribute.pop("value")
                                    else:
                                        continue
                                    if key == "imaging method" or key == "technology" or key == "assay by molecule":
                                        mt = {"@type": "DefinedTerm", "name": value}
                                        if output.get("measurementTechnique"):
                                            output["measurementTechnique"].append(mt)
                                        else:
                                            output["measurementTechnique"] = [mt]
                        elif type == "publication" or type == "publications":
                            parse_publication(sub_accno, attributes, subsection.get("links"), output)
                        elif type in known_subsection_types or subsection_pattern.match(type):
                            pass
                        else:
                            if type not in missing_subattributes:
                                missing_subattributes[type] = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
        # BioStudies data without a licence of their own fall under EMBL-EBI's terms of use
        output.setdefault("license", EBI_TERMS_OF_USE)
        return output
    except Exception as e:
        logger.error(f"Error parsing file url: https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}")
        raise e


def _withdrawn(response):
    """True when BioStudies says a study is gone: 404, or 403 "Study not accessible" for one made private."""
    if response is None:
        return False
    if response.status_code == 404:
        return True
    if response.status_code != 403:
        return False
    try:
        return response.json().get("errorMessage") == "Study not accessible"
    except ValueError:
        return False


def parse_files(input_file):
    logger.info("Making requests and parsing from Biostudies file: %s", input_file)
    missing_attributes.clear()
    missing_subattributes.clear()

    with open(input_file, "r") as f, requests.Session() as session:
        for line in f:
            if not (accno := line.strip()):
                continue
            url = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{accno}"
            try:
                data = request("GET", url, session).json()
            except requests.HTTPError as e:
                # a study made private or withdrawn since the dump
                if _withdrawn(e.response):
                    logger.warning("%s returned %s, skipped", url, e.response.status_code)
                    continue
                raise
            yield parse_file(data, accno)

    logger.info(f"Missing attributes: {missing_attributes}")
    logger.info(f"Missing subattributes: {missing_subattributes}")
