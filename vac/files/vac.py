import datetime
import logging
import math
import re
from collections import Counter

import dateutil.parser
import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

VAC_URL = "https://vac.niaid.nih.gov"

# Longest keyword kept.
MAX_KEYWORD_LENGTH = 100

# From utils/validate.py.
PLACEHOLDER_TERMS = frozenset(
    {
        "",
        "-",
        "--",
        "n/a",
        "n.a.",
        "na",
        "none",
        "null",
        "nan",
        "not available",
        "not provided",
        "not known",
        "not specified",
        "not applicable",
        "no data",
        "missing",
        "unknown",
        "normal",
        "disease",
        "(placeholder)",
    }
)


# ---------------------------------------------------------------------------
# Field mappings
# ---------------------------------------------------------------------------

# preclinicalHostSpecies.name -> (scientific name, NCBI taxon id).
HOST_SPECIES = {
    "Mouse": ("Mus musculus", "10090"),
    "Rat": ("Rattus norvegicus", "10116"),
    "Rabbit": ("Oryctolagus cuniculus", "9986"),
    "Ferret": ("Mustela putorius furo", "9669"),
    "Hamster": ("Mesocricetus auratus", "10036"),
    "Guinea Pig": ("Cavia porcellus", "10141"),
    "Pig": ("Sus scrofa", "9823"),
    "Human": ("Homo sapiens", "9606"),
}
HUMAN = HOST_SPECIES["Human"]

# NHP note keywords -> species. A note matching none is Primates.
PRIMATE_SPECIES = (
    (("rhesus", "mulatta"), ("Macaca mulatta", "9544")),
    (("cynomo", "fascicularis"), ("Macaca fascicularis", "9541")),
    (("baboon", "papio"), ("Papio anubis", "9555")),
)
PRIMATES = ("Primates", "9443")

# Hosts named in "Other" notes. Guinea pig is matched before pig.
HOST_WORDS = (
    (re.compile(r"\bguinea pigs?\b", re.I), "Guinea Pig"),
    (re.compile(r"\b(mouse|mice)\b", re.I), "Mouse"),
    (re.compile(r"\brats?\b", re.I), "Rat"),
    (re.compile(r"\brabbits?\b", re.I), "Rabbit"),
    (re.compile(r"\bferrets?\b", re.I), "Ferret"),
    (re.compile(r"\bhamsters?\b", re.I), "Hamster"),
    (re.compile(r"\bpigs?\b", re.I), "Pig"),
    (re.compile(r"\bhumans?\b", re.I), "Human"),
)
NHP_WORDS = re.compile(r"\b(nhps?|non-human primates?)\b", re.I)

# "Other" host note labels NCBI lists under no taxon, or under several, casefolded -> (taxon, NCBI taxon id).
# A label covering several genera takes the lowest taxon holding them all.
HOST_LABELS = {
    "balb/c": ("Mus musculus", "10090"),
    "c57bl6": ("Mus musculus", "10090"),
    "beagles": ("Canis lupus familiaris", "9615"),
    "canine": ("Canis lupus familiaris", "9615"),
    "canine cancer patients": ("Canis lupus familiaris", "9615"),
    "calf/cow - holstein": ("Bos taurus", "9913"),
    "thoroughbred": ("Equus caballus", "9796"),
    "standard bred horses": ("Equus caballus", "9796"),
    # Rhesus macaque model-based meta-analysis, PMID 36182824.
    "rm mbma": ("Macaca mulatta", "9544"),
    "camel": ("Camelus", "9836"),
    "adult chinchillas": ("Chinchillidae", "10150"),
    "african lion": ("Panthera leo", "9689"),
    "capuchin": ("Cebinae", "38070"),
    "coati": ("Procyonidae", "9647"),
    "fox": ("Canidae", "9608"),
    "hippo": ("Hippopotamus amphibius", "9833"),
    "langur": ("Colobinae", "9569"),
    "orangutan": ("Pongo", "9599"),
    "otter": ("Lutrinae", "169417"),
    "sea lion": ("Otariidae", "9702"),
    "slow lris": ("Nycticebus", "9469"),
    "squirrel monkey": ("Saimiri", "9520"),
    "tamarin": ("Callitrichinae", "9480"),
    "wild dog": ("Canidae", "9608"),
}

# parentOrganism.name and AREA_NOTE_TERMS agents -> NCBI taxon id, as of 2026-12-16 (merged ids
# followed: Ebolavirus, Herpesviridae, Lassa, Marburg). VAC's "Influenza" names no one taxon.
PATHOGEN_TAXA = {
    "Aeromonas salmonicida": "645",
    "Aspergillus fumigatus": "746128",
    "Bacillus anthracis": "1392",
    "Betacoronavirus 1": "694003",
    "Blastomyces dermatitidis": "5039",
    "Bordetella pertussis": "520",
    "Brugia malayi": "6279",
    "Campylobacter jejuni": "197",
    "Chlamydia trachomatis": "813",
    "Clostridioides difficile": "1496",
    "Clostridium tetani": "1513",
    "Coronavirus HKU15": "1965089",
    "Cytomegalovirus": "10358",
    "Dengue virus": "12637",
    "Ebola virus sp.": "3044781",
    "Ebolavirus": "3044781",
    "Entamoeba histolytica": "5759",
    "Enterovirus C": "138950",
    "Escherichia coli": "562",
    "Filarial nematodes": "6295",
    "Haemophilus influenzae": "727",
    "Helicobacter pylori": "210",
    "Hepatitis B virus": "10407",
    "Heron hepatitis B virus": "28300",
    "Herpes simplex virus unknown type": "126283",
    "Herpesviridae": "3044472",
    "Histophilus somni": "731",
    "Human alphaherpesvirus 2": "10310",
    "Human gammaherpesvirus 4": "10376",
    "Human immunodeficiency virus": "12721",
    "Human immunodeficiency virus 1": "11676",
    "Human orthopneumovirus": "11250",
    "Human papillomavirus": "10566",
    "Influenza A virus": "11320",
    "Influenza B virus": "11520",
    "Japanese encephalitis virus": "11072",
    "Klebsiella pneumoniae": "573",
    "Lassa mammarenavirus": "3052310",
    "Leishmania": "5658",
    "Leishmania amazonensis": "5659",
    "Leishmania donovani": "5661",
    "Leishmania major": "5664",
    "Leptospira interrogans": "173",
    "Listeria monocytogenes": "1639",
    "Marburg marburgvirus": "3052505",
    "Middle East respiratory syndrome-related coronavirus": "1335626",
    "Mycobacterium avium": "1764",
    "Mycobacterium leprae": "1769",
    "Mycobacterium tuberculosis": "1773",
    "Mycobacterium tuberculosis complex": "77643",
    "Necator americanus": "51031",
    "Neisseria gonorrhoeae": "485",
    "Onchocerca volvulus": "6282",
    "Plasmodium": "5820",
    "Plasmodium berghei": "5821",
    "Plasmodium falciparum": "5833",
    "Plasmodium vivax": "5855",
    "Plasmodium yoelii": "5861",
    "Porphyromonas gingivalis": "837",
    "Powassan virus": "11083",
    "Pseudomonas aeruginosa": "287",
    "Rabies lyssavirus": "11292",
    "Respiratory syncytial virus": "12814",
    "Salmonella": "590",
    "Salmonella enterica": "28901",
    "Schistosoma": "6181",
    "Severe acute respiratory syndrome-related coronavirus": "694009",
    "Shigella dysenteriae": "622",
    "Shigella flexneri": "623",
    "Shigella sonnei": "624",
    "Shigella sp.": "625",
    "Simian immunodeficiency virus": "11723",
    "Staphylococcus aureus": "1280",
    "Streptococcus": "1301",
    "Streptococcus pneumoniae": "1313",
    "Streptococcus pyogenes": "1314",
    'Streptococcus sp. "group A"': "36470",
    "Toxoplasma gondii": "5811",
    "Treponema pallidum": "160",
    "Trypanosoma cruzi": "5693",
    "Vaccinia virus": "10245",
    "Varicella-Zoster Virus": "10335",
    "Vibrio cholerae": "666",
    "West Nile virus": "11082",
    "Yersinia enterocolitica": "630",
    "Yersinia pestis": "632",
    "Yersinia pseudotuberculosis": "633",
    "Zika virus": "64320",
}

TAXON_IDS = {
    name.casefold(): taxon_id
    for name, taxon_id in (
        *HOST_SPECIES.values(),
        *HOST_LABELS.values(),
        *(species for _, species in PRIMATE_SPECIES),
        PRIMATES,
        *PATHOGEN_TAXA.items(),
    )
}

# Hosts whose notes name lab strains (additionalProperty "Animal model").
# Human notes give ages and cell lines.
STRAIN_HOSTS = frozenset(HOST_SPECIES) - {"Human"}

# preclinicalHostSpecies.name -> description wording.
HOST_DESCRIPTIONS = {"NHP": "non-human primate"}

# Host and route notes that name no subject.
NON_SUBJECT = re.compile(r"(in vitro|in silico|n/a)\b.*", re.I)

# immunizationRoute abbreviations. SC is VAC's SQ.
ROUTES = {
    "IM": "intramuscular immunization",
    "SQ": "subcutaneous immunization",
    "SC": "subcutaneous immunization",
    "IN": "intranasal immunization",
    "ID": "intradermal immunization",
    "SL": "sublingual immunization",
    "IP": "intraperitoneal immunization",
    "IV": "intravenous immunization",
    "IT": "intratracheal immunization",
}
ROUTE_ABBREVIATION = re.compile(r"\b(" + "|".join(ROUTES) + r")\b")

PHASES = {
    "Phase I": "Phase I clinical trial",
    "Phase II": "Phase II clinical trial",
    "Phase III": "Phase III clinical trial",
    "EUA": "Emergency Use Authorization",
}

# VAC disease area (pathogen.name / clinicalPathogen.name) -> grouping
# healthCondition (name, url). "Other" names no disease.
DISEASE_AREAS = {
    "Allergy": ("allergic disease", "http://purl.obolibrary.org/obo/MONDO_0005271"),
    "Autoimmunity": ("autoimmune disease", "http://purl.obolibrary.org/obo/MONDO_0007179"),
    "Bacteria": ("bacterial infectious disease", "http://purl.obolibrary.org/obo/MONDO_0005113"),
    "Cancer": ("cancer", "http://purl.obolibrary.org/obo/MONDO_0004992"),
    "Fungi": ("fungal infectious disease", "http://purl.obolibrary.org/obo/MONDO_0002041"),
    "Virus": ("viral infectious disease", "http://purl.obolibrary.org/obo/MONDO_0005108"),
    "Eukaryotic Pathogens": ("parasitic infectious disease", "http://purl.obolibrary.org/obo/MONDO_0005135"),
    "Haptens": ("exposure to hapten", "http://purl.obolibrary.org/obo/ECTO_9001900"),
}
GROUPING_TERMS = {name.casefold(): (name, url) for name, url in DISEASE_AREAS.values()}

# pathogen.note / clinicalPathogen.note values naming a disease or an organism,
# casefolded. Other values go to keywords.
AREA_NOTE_TERMS = {
    "pancreatic cancer": ("healthCondition", "pancreatic cancer"),
    "alzheimer's disease": ("healthCondition", "Alzheimer disease"),
    "beta-amyloid plaques (alzheimer's disease)": ("healthCondition", "Alzheimer disease"),
    "opioid overdose": ("healthCondition", "Opioid overdose"),
    "onchocerciasis": ("healthCondition", "Onchocerciasis"),
    "brugia malayi": ("infectiousAgent", "Brugia malayi"),
    "onchocerca volvulus": ("infectiousAgent", "Onchocerca volvulus"),
    "plasmodium falciparum": ("infectiousAgent", "Plasmodium falciparum"),
    "plasmodium falciparum (fp)": ("infectiousAgent", "Plasmodium falciparum"),
    "plasmodium falciparum (pf)": ("infectiousAgent", "Plasmodium falciparum"),
    "cytomegalovirus": ("infectiousAgent", "Cytomegalovirus"),
    "ebv": ("infectiousAgent", "Human gammaherpesvirus 4"),
}

# pathogen.note values describing the study design.
STUDY_DESIGN_NOTE = re.compile(
    r"(in vitro|model antigen|biodistribution).*|ovalbumin|toxicology|mechanistic studies|general", re.I
)

# clinicalParentOrganism.note values naming only a trial or phase.
TRIAL_LABEL = re.compile(r"\((trial|study) [^)]*\)|phase \d+", re.I)

# pocInstitute.name spellings of one institute.
INSTITUTE_ALIASES = {
    "UCSD": "University of California, San Diego",
    "Vaxine LTD": "Vaxine Pty Ltd",
    "Molecular Express": "Molecular Express, Inc.",
    "Tulane U": "Tulane University",
    "InImmune Corp": "Inimmune Corp.",
}

# additionalProperty name -> adjuvant list field; "Other" entries are skipped.
PROPERTY_LISTS = (
    ("Immune profile", "adjuvantImmuneProfiles"),
    ("Formulation", "adjuvantFormulations"),
    ("Characteristic", "adjuvantCharacteristics"),
    ("Combination formulation", "adjuvantCombinationFormulations"),
)
# additionalProperty name -> yes/no field, emitted when true. Names follow VAC's form labels.
PROPERTY_FLAGS = (
    ("Drug master file", "drugMasterFile"),
    ("Used in a licensed vaccine", "usedInALicensedVaccines"),
    ("Bedside mixing with antigen possible", "mixingWithAntigen"),
    ("Also used in combination adjuvant-formulation", "usedInCombination"),
)

NCT_ID = re.compile(r"NCT\d{8}")
# Non-NCT trial registrations, e.g. ACTRN12620001177943.
REGISTRY_ID = re.compile(r"[A-Z]{3,}\d{6,}")

LIST_SEPARATORS = r",|;|\s+and\s+"
ROUTE_SEPARATORS = r",|;|/|\s+and\s+"
READOUT_SEPARATORS = r",|;"
PARENTHETICAL = re.compile(r"\([^()]*\)")
ZERO_WIDTH = re.compile("[\u200b-\u200d\u2060\ufeff]")


# ---------------------------------------------------------------------------
# Static blocks
# ---------------------------------------------------------------------------

SAMPLE_TYPE = {
    "@type": "DefinedTerm",
    "name": "vaccine adjuvant",
    "identifier": "NCIT_C2554",
    "inDefinedTermSet": "NCIT",
    "url": "http://purl.obolibrary.org/obo/NCIT_C2554",
}

USAGE_INFO = {
    "@type": "CreativeWork",
    "name": "How To Use VAC",
    "url": "https://www.niaid.nih.gov/research/vaccine-adjuvant-compendium-vac",
    "description": (
        "Adjuvant records in VAC list the points of contact for each adjuvant to allow vaccine researchers to "
        "contact the intellectual property (IP) holder directly."
    ),
}

CREDIT_TEXT = (
    "Data from the NIAID Vaccine Adjuvant Compendium (VAC), https://vac.niaid.nih.gov/. Authors are encouraged "
    "to cite the Vaccine Ontology ID (VO-ID) of each adjuvant in publications."
)

# nde.py's author has no alternateName or parentOrganization: the acronym is
# folded into the name and the parent becomes an affiliation.
BASE_AUTHOR = {
    "@type": "Organization",
    "name": "Division of Allergy, Immunology, and Transplantation (DAIT)",
    "url": "https://www.niaid.nih.gov/about/dait",
    "affiliation": {"@type": "Organization", "name": "National Institute of Allergy and Infectious Diseases"},
}

NIAID_GRANT = {
    "@type": "MonetaryGrant",
    "funder": {
        "@type": "Organization",
        "name": "National Institute of Allergy and Infectious Diseases",
        "alternateName": "NIAID",
        "parentOrganization": "NIH",
    },
}


def _to_iso_date(val):
    if val is None:
        return None
    try:
        dt = dateutil.parser.parse(str(val), ignoretz=True).date().isoformat()
    except (dateutil.parser.ParserError, TypeError, OverflowError):
        logger.warning(f"Could not parse date: {val}")
        return None
    return dt


def _vac_json(endpoint, **params):
    """The JSON of an adjuvant API request; raises on an HTTP error."""
    response = requests.get(f"{VAC_URL}/api/adjuvant/{endpoint}", params=params, timeout=120)
    response.raise_for_status()
    return response.json()


def iter_vac_records():
    """Every adjuvant record: the search's ids, each fetched with /get."""
    page_size = 100
    data = _vac_json("search", clinicalTrial=-1, page=1, pageSize=page_size)
    total_pages = math.ceil(data["count"] / page_size)
    for page in range(1, total_pages + 1):
        logger.info(f"Fetching search page {page} of {total_pages}")
        if page > 1:
            data = _vac_json("search", clinicalTrial=-1, page=page, pageSize=page_size)
        for item in data["records"]:
            yield _vac_json("get", id=item["id"])


# ---------------------------------------------------------------------------
# Generic helpers
# ---------------------------------------------------------------------------


def _get(obj, *keys):
    """obj[key1][key2]..., or None once a level is missing."""
    for key in keys:
        if not isinstance(obj, dict):
            return None
        obj = obj.get(key)
    return obj


def _clean(value):
    """value without zero-width characters or repeated whitespace; None unless non-blank text."""
    if not isinstance(value, str):
        return None
    return " ".join(ZERO_WIDTH.sub("", value).split()) or None


def _names(items):
    """Cleaned names of a list of {"name": ...} objects."""
    for item in items or []:
        if isinstance(item, dict) and (name := _clean(item.get("name"))):
            yield name


def _join(items):
    """'a, b and c'."""
    items = list(items)
    return items[0] if len(items) == 1 else f"{', '.join(items[:-1])} and {items[-1]}"


def _plural(count, singular, plural):
    """'1 study', '2 studies'."""
    return f"{count} {singular if count == 1 else plural}"


def is_uninformative(value):
    """True for a placeholder, a bare "Other", or text with no letters or digits."""
    text = value.strip().casefold()
    return text in PLACEHOLDER_TERMS or text == "other" or not any(ch.isalnum() for ch in text)


def split_list(text, separators):
    """Cleaned pieces of text, split on separators outside parentheses."""
    groups = []

    def hide(match):
        groups.append(match.group())
        return f"\0{len(groups) - 1}\0"

    def restore(piece):
        return re.sub(r"\0(\d+)\0", lambda match: groups[int(match.group(1))], piece)

    pieces = re.split(separators, PARENTHETICAL.sub(hide, text), flags=re.I)
    return [piece for piece in (_clean(restore(p)) for p in pieces) if piece]


class Tally:
    """Distinct values of one output key, merged case-insensitively under their most frequent spelling."""

    def __init__(self, values=()):
        self.mentions = Counter()
        self.spellings = {}
        for value in values:
            self.add(value)

    def add(self, value):
        value = _clean(value)
        if not value:
            return
        key = value.casefold()
        self.mentions[key] += 1
        self.spellings.setdefault(key, Counter())[value] += 1

    def __len__(self):
        return len(self.mentions)

    def ranked(self):
        """Every value, by mentions, then first appearance."""
        return [self.spellings[key].most_common(1)[0][0] for key, _ in self.mentions.most_common()]

    def sorted(self):
        """Every value, alphabetically."""
        return sorted(self.ranked(), key=str.casefold)


def is_published(record):
    return record.get("status") == "Published" and bool(record.get("isActive"))


def preclinicals(record):
    """The adjuvant's active preclinical entries."""
    return [entry for entry in record.get("preclinicals") or [] if entry.get("isActive")]


def clinicals(record):
    """The adjuvant's active clinical entries."""
    return [entry for entry in record.get("clinicals") or [] if entry.get("isActive")]


# ---------------------------------------------------------------------------
# Field values
# ---------------------------------------------------------------------------


def primates(text):
    """Primate species named in an NHP note."""
    text = text.casefold()
    return [species for keywords, species in PRIMATE_SPECIES if any(keyword in text for keyword in keywords)]


def named_hosts(text):
    """Fixed-table species named in one piece of an "Other" host note."""
    found = primates(text)
    if not found and NHP_WORDS.search(text):
        found.append(PRIMATES)
    for pattern, host in HOST_WORDS:
        if pattern.search(text):
            found.append(HOST_SPECIES[host])
            break
    return found


def host_terms(entry):
    """Species names for a preclinical entry's host."""
    host = entry.get("preclinicalHostSpecies") or {}
    name = _clean(host.get("name"))
    note = _clean(host.get("note"))
    if note and (NON_SUBJECT.fullmatch(note) or is_uninformative(note)):
        note = None

    if name == "NHP":
        return [species for species, _ in primates(note or "") or [PRIMATES]]
    if name in HOST_SPECIES:
        return [HOST_SPECIES[name][0]]

    species = [name] if name and name != "Other" else []
    for piece in split_list(note, LIST_SEPARATORS) if note else []:
        if NON_SUBJECT.fullmatch(piece) or is_uninformative(piece):
            continue
        label = _clean(PARENTHETICAL.sub("", piece)) or ""
        if fixed := HOST_LABELS.get(label.casefold()):
            species.append(fixed[0])
        else:
            species.extend([scientific_name for scientific_name, _ in named_hosts(piece)] or [label])
    return [s for s in species if s]


def host_species(record):
    """species: preclinical hosts, plus Homo sapiens for each clinical entry."""
    for entry in preclinicals(record):
        yield from host_terms(entry)
    for _ in clinicals(record):
        yield HUMAN[0]


def strains(record):
    """Lab strains named in the host notes of the STRAIN_HOSTS entries."""
    for entry in preclinicals(record):
        host = entry.get("preclinicalHostSpecies") or {}
        note = _clean(host.get("note"))
        if _clean(host.get("name")) not in STRAIN_HOSTS or not note:
            continue
        if NON_SUBJECT.fullmatch(note) or is_uninformative(note):
            continue
        for piece in split_list(note, LIST_SEPARATORS):
            if not (NON_SUBJECT.fullmatch(piece) or is_uninformative(piece)):
                yield piece


def disease_areas(record):
    """pathogen.name / clinicalPathogen.name of each entry."""
    for entry in preclinicals(record):
        if area := _clean(_get(entry, "pathogen", "name")):
            yield area
    for entry in clinicals(record):
        if area := _clean(_get(entry, "clinicalPathogen", "name")):
            yield area


def area_note_terms(note):
    """(output key, value) pairs for a pathogen.note or clinicalPathogen.note."""
    note = _clean(note)
    if not note or is_uninformative(note) or STUDY_DESIGN_NOTE.fullmatch(note):
        return
    for piece in [note] if note.casefold() in AREA_NOTE_TERMS else split_list(note, LIST_SEPARATORS):
        if is_uninformative(piece) or STUDY_DESIGN_NOTE.fullmatch(piece):
            continue
        yield AREA_NOTE_TERMS.get(piece.casefold(), ("keywords", piece))


def area_notes(record, key):
    """Values of output `key` from the entries' disease-area notes."""
    notes = [_get(entry, "pathogen", "note") for entry in preclinicals(record)]
    notes += [_get(entry, "clinicalPathogen", "note") for entry in clinicals(record)]
    for note in notes:
        for field, value in area_note_terms(note):
            if field == key:
                yield value


def infectious_agents(record):
    for entry in preclinicals(record):
        if name := _clean(_get(entry, "parentOrganism", "name")):
            yield name
    for entry in clinicals(record):
        if name := _clean(_get(entry, "clinicalParentOrganism", "name")):
            yield name
    yield from area_notes(record, "infectiousAgent")


def health_conditions(record):
    """Grouping terms of the disease areas, then diseases named in area notes."""
    for area in disease_areas(record):
        if area in DISEASE_AREAS:
            yield DISEASE_AREAS[area][0]
    yield from area_notes(record, "healthCondition")


def measurement_techniques(record):
    """preclinicalReadouts names; an "Other" readout's note, split."""
    for entry in preclinicals(record):
        for readout in entry.get("preclinicalReadouts") or []:
            name = _clean(readout.get("name"))
            if name and name != "Other":
                yield name
            if note := _clean(readout.get("note")):
                yield from (piece for piece in split_list(note, READOUT_SEPARATORS) if not is_uninformative(piece))


def routes(entry):
    """Immunization routes, abbreviations expanded; an "Other" route's note, split."""
    route = entry.get("immunizationRoute") or {}
    name = _clean(route.get("name"))
    if name and name != "Other":
        yield ROUTES.get(name, name)
    note = _clean(route.get("note"))
    if not note or NON_SUBJECT.fullmatch(note):
        return
    for piece in split_list(note, ROUTE_SEPARATORS):
        if NON_SUBJECT.fullmatch(piece) or is_uninformative(piece):
            continue
        abbreviations = ROUTE_ABBREVIATION.findall(piece)
        yield from (ROUTES[abbreviation] for abbreviation in abbreviations) if abbreviations else [piece]


def chemical_natures(record):
    """adjuvantChemicalNature names; its note in place of "Other"."""
    nature = record.get("adjuvantChemicalNature") or {}
    for name in _names(nature.get("values")):
        if name == "Other":
            note = _clean(nature.get("note"))
            if note and not is_uninformative(note):
                yield note
        elif not is_uninformative(name):
            yield name


def receptors(record):
    """adjuvantReceptors names; a receptor's note in place of "Other"."""
    for receptor in record.get("adjuvantReceptors") or []:
        name = _clean(receptor.get("name"))
        if name == "Other":
            name = _clean(receptor.get("note"))
        if name and not is_uninformative(name):
            yield name


def property_values(record):
    """(name, value) pairs for additionalProperty."""
    for value in chemical_natures(record):
        yield "Chemical nature", value
    for value in receptors(record):
        yield "Receptor", value
    for label, field in PROPERTY_LISTS:
        for value in _names(record.get(field)):
            if not is_uninformative(value):
                yield label, value
    if grade := _clean(_get(record, "materialNature", "name")):
        yield "Product grade", grade
    for label, field in PROPERTY_FLAGS:
        if _get(record, field, "value") is True:
            yield label, "Yes"
    # The schema types a PropertyValue's value as a string.
    if animal_models := Tally(strains(record)).sorted():
        yield "Animal model", "; ".join(animal_models)
    for label, field in (("Storage", "storage"), ("Stability", "stability")):
        if (text := _clean(record.get(field))) and not is_uninformative(text):
            yield label, text


def keyword_candidates(record):
    """Every keyword source, for one adjuvant and its entries."""
    for field in (
        "adjuvantCharacteristics",
        "adjuvantCombinationFormulations",
        "adjuvantFormulations",
        "adjuvantImmuneProfiles",
        "adjuvantReceptors",
    ):
        yield from _names(record.get(field))
    yield from _names(_get(record, "adjuvantChemicalNature", "values"))
    for receptor in record.get("adjuvantReceptors") or []:
        yield receptor.get("note")
    yield _get(record, "materialNature", "name")
    yield record.get("mechanismofAction")

    for entry in preclinicals(record):
        yield from routes(entry)
        yield from _names(_get(entry, "preclinicalAntigen", "values"))
        yield _get(entry, "preclinicalAntigen", "note")
        yield _get(entry, "parentOrganism", "note")
    for entry in clinicals(record):
        yield from _names(_get(entry, "clinicalAntigen", "values"))
        yield _get(entry, "clinicalAntigen", "note")
        note = _clean(_get(entry, "clinicalParentOrganism", "note"))
        if note and not TRIAL_LABEL.fullmatch(note):
            yield note
        if phase := _clean(_get(entry, "phase", "name")):
            yield PHASES.get(phase, phase)

    yield from (area for area in disease_areas(record) if area != "Other")
    yield from area_notes(record, "keywords")


def keywords(record):
    for value in keyword_candidates(record):
        value = _clean(value)
        if value and not is_uninformative(value) and len(value) <= MAX_KEYWORD_LENGTH:
            yield value


def trial_ids(record):
    """clinicalTrialGovId.note without whitespace; NCT IDs upper-cased."""
    for entry in clinicals(record):
        trial_id = re.sub(r"\s", "", _get(entry, "clinicalTrialGovId", "note") or "")
        if trial_id.upper().startswith("NCT"):
            trial_id = trial_id.upper()
        if trial_id:
            yield trial_id


def pubmed_ids(record):
    for entry in preclinicals(record) + clinicals(record):
        for pmid in entry.get("pubMedIds") or []:
            pmid = str(pmid).strip()
            if pmid.isdigit():
                yield pmid
            elif pmid:
                logger.warning(f"Skipping malformed PubMed ID {pmid!r} on adjuvant {record['id']}")


# ---------------------------------------------------------------------------
# Record sections
# ---------------------------------------------------------------------------


def build_authors(record):
    """author: DAIT, then the point of contact."""
    authors = [dict(BASE_AUTHOR)]
    if name := _clean(record.get("pocName")):
        person = {"@type": "Person", "name": name, "role": "Point of contact"}
        if institute := _clean(_get(record, "pocInstitute", "name")):
            institute = INSTITUTE_ALIASES.get(institute, institute)
            person["affiliation"] = {"@type": "Organization", "name": institute}
        authors.append(person)
    return authors


def defined_term(name):
    """DefinedTerm for a species, agent or condition name, with its fixed identifiers."""
    if taxon_id := TAXON_IDS.get(name.casefold()):
        return {"@type": "DefinedTerm", "name": name, "identifier": taxon_id}
    if grouping := GROUPING_TERMS.get(name.casefold()):
        # The hub's terms stage gives MONDO terms this identifier form.
        grouping_name, url = grouping
        ontology, identifier = url.rsplit("/", 1)[-1].split("_", 1)
        return {
            "@type": "DefinedTerm",
            "name": grouping_name,
            "identifier": identifier,
            "inDefinedTermSet": ontology,
            "url": url,
        }
    return {"@type": "DefinedTerm", "name": name}


def build_trials(record):
    """isRelatedTo: the clinical entries' trial registrations."""
    related = []
    for trial_id in Tally(trial_ids(record)).sorted():
        if NCT_ID.fullmatch(trial_id):
            related.append(
                {
                    "@type": "CreativeWork",
                    "identifier": trial_id,
                    "url": f"https://clinicaltrials.gov/study/{trial_id}",
                    "relationship": "clinical trial registration",
                }
            )
        elif REGISTRY_ID.fullmatch(trial_id) and not trial_id.startswith("NCT"):
            related.append(
                {"@type": "CreativeWork", "identifier": trial_id, "relationship": "clinical trial registration"}
            )
        else:
            logger.warning(f"Skipping malformed trial ID {trial_id!r} on adjuvant {record['id']}")
    return related


def build_description(record, name, agents):
    """The templated description of one adjuvant."""
    sentences = [f"{name} is a vaccine adjuvant in the NIAID Vaccine Adjuvant Compendium (VAC)."]
    if natures := list(dict.fromkeys(chemical_natures(record))):
        sentences.append(f"Chemical nature: {_join(natures)}.")
    if targets := list(dict.fromkeys(receptors(record))):
        sentences.append(f"{'Receptor' if len(targets) == 1 else 'Receptors'}: {_join(targets)}.")
    if mechanism := _clean(record.get("mechanismofAction")):
        sentences.append(f"Mechanism of action: {mechanism.rstrip('.')}.")

    hosts = Counter()
    for entry in preclinicals(record):
        host = _clean(_get(entry, "preclinicalHostSpecies", "name"))
        if host and host != "Other":
            hosts[HOST_DESCRIPTIONS.get(host, host.lower())] += 1
    studies = []
    if preclinical_count := len(preclinicals(record)):
        in_hosts = f" in {_join(host for host, _ in hosts.most_common())}" if hosts else ""
        studies.append(f"{_plural(preclinical_count, 'preclinical study', 'preclinical studies')}{in_hosts}")
    if clinical_count := len(clinicals(record)):
        studies.append(_plural(clinical_count, "clinical study", "clinical studies"))
    if studies:
        if len(agents) > 5:
            against = f", against {len(agents)} pathogens including {_join(agents.ranked()[:5])}"
        else:
            against = f", against {_join(agents.ranked())}" if len(agents) else ""
        sentences.append(f"VAC lists {', and '.join(studies)}{against}.")
    return " ".join(sentences)


# ---------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------


def build_record(record):
    """Build the Sample record for one VAC adjuvant."""
    url = f"{VAC_URL}/view?id={record['id']}"
    output = {
        "@context": "http://schema.org/",
        "@type": "Sample",
        "additionalType": "BioSample",
        "_id": f"vac_{record['id']}",
        "identifier": str(record["id"]),
        "url": url,
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "NIAID Vaccine Adjuvant Compendium (VAC)",
            "url": VAC_URL,
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": url,
        },
        "sampleType": SAMPLE_TYPE,
        "conditionsOfAccess": "Open",
        "usageInfo": USAGE_INFO,
        "creditText": CREDIT_TEXT,
        "author": build_authors(record),
    }

    name = _clean(record.get("adjuvantName"))
    if name:
        output["name"] = name
    if vo_id := _clean(record.get("voId")):
        output["sameAs"] = f"http://purl.obolibrary.org/obo/{vo_id}"

    agents = Tally(infectious_agents(record))
    output["description"] = build_description(record, name or f"VAC adjuvant {record['id']}", agents)

    if created := _to_iso_date(record.get("createdDate")):
        output["dateCreated"] = created
    if modified := _to_iso_date(record.get("lastUpdated")):
        output["dateModified"] = modified

    for key, values in (
        ("species", Tally(host_species(record))),
        ("infectiousAgent", agents),
        ("healthCondition", Tally(health_conditions(record))),
    ):
        if terms := values.sorted():
            output[key] = [defined_term(term) for term in terms]

    if techniques := Tally(measurement_techniques(record)).sorted():
        output["measurementTechnique"] = [{"@type": "DefinedTerm", "name": term} for term in techniques]
    if words := Tally(keywords(record)).sorted():
        output["keywords"] = words
    if properties := list(dict.fromkeys(property_values(record))):
        output["additionalProperty"] = [
            {"@type": "PropertyValue", "name": label, "value": value} for label, value in properties
        ]

    if registrations := build_trials(record):
        output["isRelatedTo"] = registrations

    # The hub's citations stage reads pmids as one comma-separated string.
    if pmids := Tally(pubmed_ids(record)).sorted():
        output["pmids"] = ", ".join(sorted(pmids, key=int))

    if _get(record, "supportedByNiad", "value"):
        output["funding"] = [NIAID_GRANT]

    return output


def parse():
    """Yield one Sample record per published VAC adjuvant."""
    count = 0
    for record in iter_vac_records():
        if is_published(record):
            count += 1
            yield build_record(record)
    if not count:
        raise RuntimeError("VAC returned no published adjuvants")
