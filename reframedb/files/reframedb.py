import json
import logging
import re
import time
from datetime import datetime

import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

CATALOG_NAME = "Repurposing, Focused Rescue, and Accelerated Medchem Database (REFRAMEdb)"
CATALOG_URL = "https://reframedb.org/"
ASSAY_URL = "https://reframedb.org/assays/"

# What reframedb.org's "Cite REFRAME" box asks users to cite.
CREDIT_TEXT = (
    "Janes J, Young ME, Chen E, et al. The ReFRAME library as a comprehensive drug repurposing library and its"
    " application to the treatment of cryptosporidiosis. Proc Natl Acad Sci U S A. 2018;115(42):10750–10755."
    " doi:10.1073/pnas.1810137115"
)

# The site's terms of use for the licensed compound data its assays report.
USAGE_INFO = {"@type": "CreativeWork", "name": "REFRAMEdb terms of use", "url": "https://reframedb.org/about#terms"}

# The assay fields after the summary in the description, as (heading, field).
DESCRIPTION_SECTIONS = (
    ("Indication", "indication"),
    ("Purpose", "purpose"),
    ("Protocol", "protocol"),
    ("Readout", "readout"),
    ("Detection Method", "detection_method"),
    ("Detection Reagents", "detection_reagents"),
    ("Components", "components"),
    ("Drug Concentration", "drug_conc"),
)

# The assay list's screened-compound counts, as (field, what the count is).
SCREENED_COUNTS = (
    ("primary_screened", "compounds in the primary screen"),
    ("dr_screened", "compounds in dose response"),
)

# A failed request for an assay's details is made again after each of these waits, in seconds.
DETAILS_RETRY_WAITS = (10, 30, 60)
DETAILS_TIMEOUT = 30
# An assay that still has no details gets its record from its assay list entry. Past this share of the
# listed assays the site is failing, not a few assays, and the crawl stops without saving a file.
MAX_LIST_ONLY_SHARE = 0.05

# Field values that say nothing about the assay.
PLACEHOLDERS = {
    "",
    "not provided",
    "not known",
    "unknown",
    "n/a",
    "na",
    "none",
    "not applicable",
    "counter screen",
    "counterscreening",
}

# Author names are too inconsistent to parse, so each name is mapped by hand
# to an affiliation (or None), as it appears in the authors string.
AUTHORS = {
    "Thomas Rogers": "USCD and Scripps Research",
    "Brad Spellberg": "University of Southern California, Los Angeles CA",
    "Brian M. Luna": "University of Southern California, Los Angeles CA",
    "Case W. McNamara": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Kerstin Gagaring": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Malina Bakowski": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Michael Green": "University of Massachusetts Medical School",
    "Jingxin Wang": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Michael Harbut": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Lindsay Flint": None,
    "Yulia Ovechkina": None,
    "Alan Chu": None,
    "Shuibing Chen": None,
    "Judy Sakanari": "University of California, San Francisco Dept. of Pharmaceutical Chemistry",
    "Melissa S. Love": "California Institute for Biomedical Research (Calibr), La Jolla, CA",
    "Martin Redhead": "Head of Quantitative Pharmacology (ExScientia)",
    "Joanna Evans": "Center for Discovery and Innovation, Hackensack Meridian Health, Nutley, NJ",
    "Prof. Pierre Buffet MD": "INTS, Paris, France",
    "Karen Wolff": "California Institute for Biomedical Research (Calibr), La Jolla, CA",
    "Changyou Lin": None,
    "Cheryl N Miller": "NRC Research Associate, Molecular and Translational Sciences Division, USAMRIID",
    "Ryan Choi": "University of Washington, CERID, Seattle, WA",
    "Thomas Pietschmann": "TWINCORE",
    "Deli Huang": None,
    "Jose L. Lopez-Ribot": "The University of Texas at San Antonio (UTSA), San Antonio TX",
    "Laura Riva": None,
    "Malina A. Bakowski": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Alyssa Manning": None,
    "Steven De Jonghe": "Rega Institute, KU Leuven, Belgium",
    "Robert Bostwick": "(Southern Research, HTS Center), Birmingham, Alabama",
    "Monica Kangussu-Marcolino": "Stanford University, StanfordCA",
    "Huihui Mou": "Scripps Research Institute, Jupiter, FL",
    "Christopher A. Rice": "University of Georgia",
    "Dennis E. Kyle": "University of Georgia",
    "Jair Siqueira-Neto": "University of California, San Diego",
    "Kristen Johnson": None,
    "Emily Chen": None,
    "John Malona": "Associate Director (Jnana Therapeutics)",
    "Miglianico, Marie": "TropIQ Health Sciences, The Netherlands",
    "Sameera Patel": None,
    "Beatrice Cubitt": "Scientific Associate; TSRI, Department of Immunology and Microbiology",
    "Erica Penn": "Walter Reed Army Institute of Research, Silver Spring, MD",
    "Anjan Debnath": "UCSD, San Diego CA",
    "Christopher L. Barratt": "University of Dundee",
    "Christina Stallings": "Washington University School of Medicine",
    "Andrea J. Pruijssers": "Research Assistant Professor of Pediatrics, (Vanderbilt University Medical Center, Nashville, TN, USA)",
    "David Nemazee": "Professor, Department of Immunology and Microbiology, The Scripps Research Institute",
    "Hui Guo": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Walter J. Sandoval-Espinola": "Postdoctoral Fellow in Chemistry and Chemical Biology (Harvard University)",
    "Sam J Wilson": "MRC University of Glasgow Centre for Virus Research",
    "Meredith Davis-Gardner": "The Scripps Research Institute, Jupiter, FL",
    "Kenneth Keiler": "Professor of Biochemistry & Molecular Biology, Penn State University",
    "Amanda Brown": "Cornell University, Ithaca, NY",
    "Tanya Parish": None,
    "David G. Russell": "Cornell University, Ithaca, NY",
    "Franz S. Gruber": "University of Dundee",
    "Yuka Otsuka": "Scripps Research Institute, Jupiter, FL",
    "Gretchen Ehrenkaufer": "Stanford University, StanfordCA",
    "Paul Andrews": "University of Dundee",
    "Feng Wang": "Calibr at Scripps Research",
    "Chen, Shuibing": None,
    "Duan, Xiaohua": None,
    "Dechering, Koen": "TropIQ Health Sciences, The Netherlands",
    "Linghang Peng": None,
    "Mitchell V. Hull": "California Institute for Biomedical Research (Calibr), La Jolla CA",
    "Emily P. Balskus": "Professor of Chemistry and Chemical Biology (Harvard University)",
    "Jason Wang": "Kansas University",
    "Juan C. de la Torre": "TSRI, Department of Immunology and Microbiology",
    "Yujin Kim": "Postdoctoral Fellow; TSRI, Department of Immunology and Microbiology",
}
# The name to show for an author listed as "Family, Given" or with titles.
AUTHOR_DISPLAY_NAMES = {
    "Chen, Shuibing": "Shuibing Chen",
    "Duan, Xiaohua": "Xiaohua Duan",
    "Miglianico, Marie": "Marie Miglianico",
    "Dechering, Koen": "Koen Dechering",
    "Prof. Pierre Buffet MD": "Pierre Buffet",
}
# Organizations named in authors strings. They are the affiliation of the people
# listed with them, so they are authors only when no person is matched.
AUTHOR_ORGANIZATIONS = {
    "California Institute for Biomedical Research (Calibr), La Jolla, CA": "California Institute for Biomedical Research (Calibr)",
    "Global Antibiotic Research and Development Partnership": "Global Antibiotic Research and Development Partnership (GARDP)",
    "Kansas University": "Kansas University",
    "Washington University School of Medicine": "Washington University School of Medicine",
}
AUTHOR_PATTERNS = [
    (key, re.compile(r"(?<!\w)" + re.escape(key) + r"(?!\w)")) for key in list(AUTHORS) + list(AUTHOR_ORGANIZATIONS)
]
EMAIL = re.compile(r"\S+@\S+\.\w+")
# Form prompts some submitters left in front of their names.
AUTHOR_PREFIX = re.compile(r"^\s*(?:FIX:|Contact Name\b|Author in format[^(]*\(Location\)[^A-Za-z]*)\s*", re.I)

ASSAY_ID = re.compile(r"\bA\d{5}\b")
# A summary opening "Secondary assay for A00440" or "This is a counter assay for ...".
SECONDARY_ASSAY = re.compile(r"^\s*(?:this is an?\s+)?(?:secondary|counter)", re.I)


def _unique(values):
    return list(dict.fromkeys(values))


def map_authors(authors):
    """Authors and organizations named in an assay's free-text authors string."""
    text = " ".join(EMAIL.sub(" ", authors).split())
    if text.casefold().rstrip(".") in PLACEHOLDERS:
        return []

    # Keep the longest name at each place, so "Chen" inside "Emily Chen" is not an author too.
    matches = sorted(
        ((m.start(), m.end(), key) for key, pattern in AUTHOR_PATTERNS for m in pattern.finditer(text)),
        key=lambda match: match[0] - match[1],
    )
    kept = []
    for start, end, key in matches:
        if all(end <= kept_start or start >= kept_end for kept_start, kept_end, _ in kept):
            kept.append((start, end, key))
    keys = _unique(key for _, _, key in sorted(kept))

    people = []
    for key in keys:
        if key not in AUTHORS:
            continue
        person = {"@type": "Person", "name": AUTHOR_DISPLAY_NAMES.get(key, key)}
        if affiliation := AUTHORS[key]:
            person["affiliation"] = {"@type": "Organization", "name": affiliation}
        people.append(person)
    if people:
        return people

    organizations = [
        {"@type": "Organization", "name": AUTHOR_ORGANIZATIONS[key]} for key in keys if key in AUTHOR_ORGANIZATIONS
    ]
    if organizations:
        return organizations

    if name := AUTHOR_PREFIX.sub("", text).strip(" ,;"):
        return [{"@type": "Person", "name": name}]
    return []


def _assay_reference(assay_id, title):
    """Another REFRAMEdb assay, as an isBasedOn or isRelatedTo entry."""
    reference = {
        "@type": "CreativeWork",
        "identifier": assay_id,
        "url": ASSAY_URL + assay_id,
        "includedInDataCatalog": {"@type": "DataCatalog", "name": CATALOG_NAME, "url": CATALOG_URL},
    }
    if title:
        reference["name"] = title
    return reference


def map_related_assays(metadata, listing):
    """The assays a secondary or counter assay follows up (isBasedOn), and the others it names (isRelatedTo).

    `listing` maps every REFRAMEdb assay id to its assay list entry; ids not in it are not linked.
    """
    own_id = metadata.get("assay_id")
    summary = metadata.get("summary") or ""
    based_on = []
    if SECONDARY_ASSAY.match(summary):
        first_sentence = re.split(r"(?<=\.)\s", summary.strip(), maxsplit=1)[0]
        based_on = _unique(a for a in ASSAY_ID.findall(first_sentence) if a != own_id and a in listing)
    named = ASSAY_ID.findall(f"{summary} {metadata.get('purpose') or ''}")
    related = _unique(a for a in named if a != own_id and a in listing and a not in based_on)

    output = {}
    if based_on:
        output["isBasedOn"] = [_assay_reference(a, listing[a].get("title")) for a in based_on]
    if related:
        output["isRelatedTo"] = [_assay_reference(a, listing[a].get("title")) for a in related]
    return output


def map_screened_compounds(assay):
    """The compounds an assay screened, from its assay list entry, as a Sample.

    primary_screened is a count, or "secondary" / "not available" for an assay
    without a primary screen; 0 means none screened yet.
    """
    quantities = []
    for field, label in SCREENED_COUNTS:
        count = str(assay.get(field) or "").strip()
        if count.isdigit() and int(count) > 0:
            quantities.append(
                {"@type": "QuantitativeValue", "value": int(count), "unitText": "compounds", "name": label}
            )
    if not quantities:
        return None
    return {"@type": "Sample", "sampleQuantity": quantities}


def parse_publish_date(value):
    """REFRAMEdb's publish_date ("10/5/2022") as an ISO date, or None."""
    try:
        return datetime.strptime(str(value).strip(), "%m/%d/%Y").date().isoformat()
    except ValueError:
        return None


def fetch_assay_details(assay_id):
    """An assay's assay_details answer, or None when the request fails every time."""
    url = f"https://reframedb.org/api/assay_details?aid={assay_id}"
    for wait in (*DETAILS_RETRY_WAITS, None):
        try:
            response = requests.get(url, timeout=DETAILS_TIMEOUT)
            response.raise_for_status()
            return response.json()[0]
        except requests.RequestException as error:
            if wait is None:
                logger.warning("assay_details failed for %s: %s", assay_id, error)
                return None
            logger.warning("assay_details failed for %s: %s; trying again in %s s", assay_id, error, wait)
            time.sleep(wait)


def details_from_listing(assay):
    """An assay's list entry under assay_details' field names, for an assay whose details cannot be had.

    The list gives the titles, summary, purpose, indication, type and publish date as assay_details
    does, except that it capitalizes the type. It has no authors, bibliography, protocol, readout,
    detection method, detection reagents, components or drug concentration.
    """
    return {**assay, "assay_title": assay.get("title"), "assay_type": (assay.get("assay_type") or "").lower()}


def parse():
    # retrieve entire list of assays with min details
    assay_list_url = "https://reframedb.org/api/assay_list"
    response = requests.get(assay_list_url)
    assays = json.loads(response.text)

    # Each assay's list entry, to request its full details: its title links assays to each other,
    # and it carries the screened-compound counts, which assay_details leaves out.
    listing = {assay["assay_id"]: assay for assay in assays}

    count = 0
    list_only = []
    for id in listing:
        # ping individual assay url to get full metadata
        metadata = fetch_assay_details(id)
        if metadata is None:
            # REFRAMEdb lists the assay, so it keeps a record, made from what the list says about it.
            list_only.append(id)
            if len(list_only) > MAX_LIST_ONLY_SHARE * len(listing):
                raise RuntimeError(
                    f"assay_details failed for {len(list_only)} assays, more than {MAX_LIST_ONLY_SHARE:.0%}"
                    f" of the {len(listing)} listed: {', '.join(list_only)}"
                )
            logger.warning("No details for %s: its record is made from its assay list entry alone", id)
            metadata = details_from_listing(listing[id])
        # transform the response
        count += 1
        if count % 25 == 0:
            logger.info("Parsed %s records", count)

        output = {
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": CATALOG_NAME,
                "versionDate": datetime.today().isoformat(),
                "url": CATALOG_URL,
            },
            "@type": "Dataset",
            "creditText": CREDIT_TEXT,
        }
        if assay_id := metadata.get("assay_id"):
            output["identifier"] = assay_id
            output["_id"] = "ReframeDB_" + id
            output["url"] = ASSAY_URL + id
            output["includedInDataCatalog"]["archivedAt"] = ASSAY_URL + id
        if assay_title := metadata.get("assay_title"):
            output["name"] = assay_title
        if title_short := metadata.get("title_short"):
            output["alternateName"] = title_short
        if authors := metadata.get("authors"):
            if author_list := map_authors(authors):
                output["author"] = author_list
        indication = " ".join(str(metadata.get("indication") or "").split()).rstrip(".")
        if indication.casefold() in PLACEHOLDERS:
            indication = ""
        # The description strings the assay's text fields together. The indication is
        # among them so the hub's EXTRACT stage can mine its pathogens and diseases.
        sections = [metadata.get("summary")]
        for heading, field in DESCRIPTION_SECTIONS:
            value = indication if field == "indication" else metadata.get(field)
            if value:
                sections.append(f"{heading}\n{value}")
        if description := "\n".join(section for section in sections if section):
            output["description"] = description
        if indication:
            output["healthCondition"] = {"@type": "DefinedTerm", "name": indication}
        if sample := map_screened_compounds(listing[id]):
            output["sample"] = sample
        if assay_type := metadata.get("assay_type"):
            normalized_assay_type = assay_type.replace(";", ",")
            split_names = [name_part.replace(".", "").strip() for name_part in normalized_assay_type.split(",")]
            # The hub maps these names through a curated lookup, so they are kept as written.
            measurement_techniques = [{"@type": "DefinedTerm", "name": name} for name in _unique(split_names) if name]
            if measurement_techniques:
                output["measurementTechnique"] = measurement_techniques
        if bibliography := metadata.get("bibliography"):
            pmid_candidate = str(bibliography).split(".")[0]
            if re.match(r"^\d+$", pmid_candidate):
                output["pmids"] = pmid_candidate
            else:
                logger.warning("Skipping invalid pmid from bibliography for %s: %r", id, bibliography)
        if published := parse_publish_date(metadata.get("publish_date")):
            output["datePublished"] = published
        output.update(map_related_assays(metadata, listing))

        # set conditionsOfAccess and isAccessibleForFree
        output["conditionsOfAccess"] = "Restricted"
        output["isAccessibleForFree"] = True
        output["usageInfo"] = dict(USAGE_INFO)

        yield output

    logger.info("Finished Parsing. Total Records: %s", count)
    if list_only:
        logger.warning("%s records made from the assay list alone: %s", len(list_only), ", ".join(list_only))
