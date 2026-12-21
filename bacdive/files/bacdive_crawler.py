import datetime
import html
import logging
import re
import time

import dateutil.parser
import requests

import bacdive

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

SPARQL_URL = "https://sparql.dsmz.de/api/bacdive"
STRAIN_QUERY = (
    "SELECT ?s WHERE { ?s a <https://purl.dsmz.de/schema/Strain> }"
)
BATCH_SIZE = 100    # v2 fetch endpoint cap
SLEEP = 0.05        # seconds between fetch calls
SCAN_STOP = 3  # empty batches in a row that end the scan past SPARQL's last id

# From each strain's landing page: its JSON-LD creator, and the paper under "How to cite"
AUTHOR = {"@type": "Organization", "name": "BacDive"}
CREDIT_TEXT = (
    "BacDive in 2025: the core database for prokaryotic strain data. Isabel Schober, Julia Koblitz, "
    "Joaquim Sardà Carbasse, Christian Ebeling, Marvin Leon Schmidt, Adam Podstawka, Rohit Gupta, "
    "Vinodh Ilangovan, Javad Chamanara, Jörg Overmann, Lorenz Christian Reimer. Nucleic Acids Research, "
    "database issue 2025. https://doi.org/10.1093/nar/gkae959"
)

# measurementTechnique names as the "mt mappings" sheet's bacdive_new tab lists them. Each subsection of
# these sections is one, an API kit "<kit> test strip".
TECHNIQUE_SECTIONS = ("Morphology", "Culture and growth conditions", "Physiology and metabolism")
TECHNIQUE_RENAMES = {"antibiogram V2": "antibiogram"}
CELL_TESTS = {"gram stain": "Gram staining", "motility": "motility"}
METABOLITE_TESTS = {
    "methylred-test": "methyl red test",
    "voges-proskauer-test": "Voges-Proskauer test",
    "indole test": "indole test",
}
SEQUENCE_TECHNIQUES = {
    "16S sequences": "16S rRNA gene sequencing",
    "Genome sequences": "whole genome sequencing",
    "GC content": "GC content",
}

def insert_value(d, key, value, extend=False):
    """ Insert a value into a dictionary, handling existing keys by converting to lists or extending strings as needed.
    """

    if key in d and not extend:
        if isinstance(d[key], list):
            if isinstance(value, list):
                for item in value:
                    if item not in d[key]:
                        d[key].append(item)
            elif value not in d[key]:
                d[key].append(value)
        else:
            if isinstance(value, list):
                d[key] = [d[key]] + [v for v in value if v != d[key]]
            elif d[key] != value:
                d[key] = [d[key], value]
    elif d.get(key) and extend:
        d[key] = (d.get(key) + " " + value).strip()
    else:
        d[key] = value

def get_all_bacdive_ids():
    """Return a sorted list of every BacDive strain ID via SPARQL."""
    logger.info("Fetching all BacDive IDs via SPARQL...")
    resp = requests.get(
        SPARQL_URL,
        params={"query": STRAIN_QUERY},
        headers={"Accept": "application/sparql-results+json"},
        timeout=120,
    )
    resp.raise_for_status()
    bindings = resp.json()["results"]["bindings"]
    ids = []
    for b in bindings:
        uri = b["s"]["value"]
        ids.append(int(uri.rsplit("/", 1)[-1]))
    ids.sort()
    return ids


def _fetch(client, ids):
    """Yield (bacdive_id, record_dict) for the `ids` the API has."""
    if client.search(id=ids) == 0:
        return
    for entry in client.retrieve():
        yield entry.get("General", {}).get("BacDive-ID"), entry


def iter_bacdive_records(ids=None, sleep=SLEEP):
    """Yield (bacdive_id, record_dict) for every ID (all of BacDive by default)."""
    scan = ids is None
    if scan:
        ids = get_all_bacdive_ids()
    logger.info(f"Fetching BacDive records for {len(ids)} IDs...")
    client = bacdive.BacdiveClient()  # public=True -> no auth
    for i in range(0, len(ids), BATCH_SIZE):
        logger.info(f"Fetching IDs {min(i + BATCH_SIZE, len(ids))} out of {len(ids)}...")
        yield from _fetch(client, ids[i:i + BATCH_SIZE])
        time.sleep(sleep)
    if not scan:
        return
    # SPARQL can lag a release (2026-12-21: last id 174334, the API's 181323). New strains take the next ids.
    start, empty = ids[-1] + 1, 0
    while empty < SCAN_STOP:
        logger.info(f"Fetching IDs {start} to {start + BATCH_SIZE - 1} after the SPARQL list...")
        found = list(_fetch(client, list(range(start, start + BATCH_SIZE))))
        yield from found
        empty = 0 if found else empty + 1
        start += BATCH_SIZE
        time.sleep(sleep)



def _as_list(v):
    """Return a value as a list, or an empty list if None. If the value is already a list, return it unchanged."""
    if v is None:
        return []
    if not isinstance(v, list):
        return [v]
    return v


# Markup tags such as <I>, </i>, <sub>; not a "<" or ">" in text.
_TAG_RE = re.compile(r"</?[A-Za-z][A-Za-z0-9]*(?:\s[^<>]*)?/?>")


def _strip_tags(text):
    """`text` without markup tags or entities, whitespace collapsed."""
    return " ".join(html.unescape(_TAG_RE.sub("", str(text))).split())


_LENGTH_RE = re.compile(
    r"^\s*(?P<min>\d+(?:\.\d+)?)(?:\s*-\s*(?P<max>\d+(?:\.\d+)?))?\s*(?P<unit>[µu]m|nm|mm)?\s*$"
)


def _parse_quantitative_length(val, name):
    """Parse 'X[-Y] unit' into a QuantitativeValue, else None."""
    if val is None:
        return None
    m = _LENGTH_RE.match(str(val))
    if not m:
        return None
    entry = {"@type": "QuantitativeValue", "name": name}
    mn = float(m.group("min"))
    if mx := m.group("max"):
        entry["minValue"] = mn
        entry["maxValue"] = float(mx)
    else:
        entry["value"] = mn
    if unit := m.group("unit"):
        entry["unitText"] = "um" if unit in ("µm", "um") else unit
    return entry


_DOI_VERSION_DATE_RE = re.compile(r"\.(\d{4})(\d{2})(\d{2})\.\d+$")


# Two parse defaults that differ in year, month and day: a part dateutil took from the default
# comes out different between the two parses.
DATE_DEFAULTS = (datetime.datetime(2000, 1, 1), datetime.datetime(2001, 2, 2))


def _to_iso_date(val):
    """`val` as YYYY-MM-DD, YYYY-MM or YYYY, at the precision the source gave; None without a year."""
    if val is None:
        return None
    try:
        first, second = (dateutil.parser.parse(str(val), ignoretz=True, default=d) for d in DATE_DEFAULTS)
    except (dateutil.parser.ParserError, TypeError, ValueError, OverflowError):
        logger.warning(f"Could not parse date: {val}")
        return None
    if first.year != second.year:
        return None
    if first.month != second.month:
        return f"{first.year:04d}"
    if first.day != second.day:
        return f"{first.year:04d}-{first.month:02d}"
    return first.date().isoformat()


def _techniques(record):
    """measurementTechnique names for what BacDive recorded about the strain."""
    names = []
    for section in TECHNIQUE_SECTIONS:
        for key, value in (record.get(section) or {}).items():
            if value:
                names.append(f"{key} test strip" if key.startswith("API ") else TECHNIQUE_RENAMES.get(key, key))
    for cell in _as_list((record.get("Morphology") or {}).get("cell morphology")):
        names.extend(name for key, name in CELL_TESTS.items() if cell.get(key))
    for test in _as_list((record.get("Physiology and metabolism") or {}).get("metabolite tests")):
        names.extend(name for key, name in METABOLITE_TESTS.items() if test.get(key))
    sequences = record.get("Sequence information") or {}
    names.extend(name for key, name in SEQUENCE_TECHNIQUES.items() if sequences.get(key))
    # GC-content methods: "thermal denaturation, midpoint method (Tm)", "fluorimetric" ...
    names.extend(gc["method"] for gc in _as_list(sequences.get("GC content")) if gc.get("method"))
    return list(dict.fromkeys(names))


def parse():
    count = 0
    for bid, record in iter_bacdive_records():
        general = record.get("General") or {}
        natc = record.get("Name and taxonomic classification") or {}
        # BacDive's merged duplicates: empty but for the id
        if not natc:
            continue
        isolation_root = record.get("Isolation, sampling and environmental information") or {}
        sequence_info = record.get("Sequence information") or {}
        literature = record.get("Literature") or {}
        references = record.get("Reference") or []
        morphology = record.get("Morphology") or {}

        _id = general.get("BacDive-ID")
        if not _id:
            continue
        url = f"https://bacdive.dsmz.de/strain/{_id}"

        output = {
            "@context": "http://schema.org/",
            "@type": "Dataset",
            "_id": f"bacdive_{_id}",
            "identifier": str(_id),
            "url": url,
            "distribution": [
                {
                    "@type": "DataDownload",
                    "contentUrl": f"https://api.bacdive.dsmz.de/v2/fetch/{_id}",
                    "encodingFormat": "application/json",
                }
            ],
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Bacterial Diversity Metadatabase (BacDive)",
                "url": "https://bacdive.dsmz.de/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "conditionsOfAccess": "Open",
            "license": "https://creativecommons.org/licenses/by/4.0/",
            "isAccessibleForFree": True,
            "author": AUTHOR,
            "creditText": CREDIT_TEXT,
        }
        # The strain
        sample = {"@type": "Sample"}

        if desc := general.get("description"):
            insert_value(output, "description", desc, extend=True)

        if kw := general.get("keywords"):
            insert_value(output, "keywords", kw)

        # NCBI tax id → infectiousAgent (strain preferred over species)
        for level in ("strain", "species"):
            match = next(
                (e for e in _as_list(general.get("NCBI tax id"))
                 if e.get("Matching level") == level),
                None,
            )
            if match and (tax_id := match.get("NCBI tax id")) is not None:
                ia = {"@type": "DefinedTerm", "identifier": str(tax_id)}
                insert_value(output, "infectiousAgent", ia)
                break

        if doi := general.get("doi"):
            insert_value(output, "doi", doi)
            # The DOI names the record's version by its release date: 10.13145/bacdive24493.20260601.11
            if m := _DOI_VERSION_DATE_RE.search(doi):
                try:
                    output["dateModified"] = datetime.date(*map(int, m.groups())).isoformat()
                except ValueError:
                    logger.warning(f"No date in DOI {doi}")

        # LPSN synonyms → keywords; as taxon entries the hub resolved some to other taxa
        for syn in _as_list((natc.get("LPSN") or {}).get("synonyms")):
            if name := syn.get("synonym"):
                insert_value(output, "keywords", name)

        # Culture-collection numbers and strain designations → sample.identifier
        ccns = []
        if ccn_str := literature.get("culture collection no."):
            ccns.extend(c.strip() for c in str(ccn_str).split(",") if c.strip())
        if dsm := general.get("DSM-Number"):
            if f"DSM {dsm}" not in ccns:
                ccns.append(f"DSM {dsm}")
        designations = [d.strip() for d in str(natc.get("strain designation") or "").split(",") if d.strip()]
        strain_ids = list(dict.fromkeys(ccns + designations))

        # Matches the BacDive page name: species (first 3 of culture collection nos. + strain designations)
        if species := (natc.get("LPSN") or {}).get("species") or natc.get("species"):
            output["name"] = f"{species} ({', '.join(strain_ids[:3])})" if strain_ids else species

        for strain_id in strain_ids:
            insert_value(sample, "identifier", strain_id)

        # Isolation entries (single dict or list)
        dates = {}
        for iso in _as_list(isolation_root.get("isolation")):
            if st := _strip_tags(iso.get("sample type") or ""):
                insert_value(sample, "sampleType", {"@type": "DefinedTerm", "name": st})

            # Where the strain was isolated
            loc = {"@type": "AdministrativeArea", "locationType": "collection"}
            if country := iso.get("country"):
                loc["name"] = country
                loc["administrativeType"] = "country"
            if cc := iso.get("origin.country"):
                loc["identifier"] = cc
            geo = {"@type": "GeoCoordinates"}
            for key in ("latitude", "longitude"):
                raw = iso.get(key)
                if raw is None:
                    continue
                try:
                    geo[key] = float(raw)
                except (TypeError, ValueError):
                    pass
            if len(geo) > 1:
                loc["geo"] = geo
            if len(loc) > 2:  # more than its @type and locationType
                insert_value(output, "spatialCoverage", loc)

            if continent := iso.get("continent"):
                insert_value(
                    output,
                    "spatialCoverage",
                    {
                        "@type": "AdministrativeArea",
                        "name": continent,
                        "administrativeType": "continent",
                        "locationType": "collection",
                    },
                )
            if host := iso.get("host species"):
                insert_value(output, "species", {"@type": "DefinedTerm", "name": host})
            for key in ("sampling date", "isolation date"):
                if d := _to_iso_date(iso.get(key)):
                    dates.setdefault(key, d)
            for key in ("enrichment culture composition", "isolation procedure"):
                if val := iso.get(key):
                    insert_value(sample, "collectionMethod", val)

        # A Dataset's sample record has no date properties
        for key, d in dates.items():
            insert_value(
                output,
                "temporalCoverage",
                {"@type": "TemporalInterval", "name": key, "temporalType": "collection", "startDate": d, "endDate": d},
            )

        # Isolation source categories ("#Host", "#Mammals") → keywords; a Dataset has no environmentalSystem
        for cat in _as_list(isolation_root.get("isolation source categories")):
            for _, v in cat.items():
                if v and (v := v.lstrip("#").strip()):
                    insert_value(output, "keywords", v)

        # Sequence information → isBasisFor (Genome + 16S accessions)
        for key in ("Genome sequences", "16S sequences"):
            for s in _as_list(sequence_info.get(key)):
                entry = {"@type": "ScholarlyArticle"}
                if name := s.get("description"):
                    entry["name"] = name
                ident = s.get("INSDC accession") or s.get("accession")
                if ident:
                    entry["identifier"] = str(ident)
                if entry:
                    entry["@type"] = "CreativeWork"
                    insert_value(output, "isBasisFor", entry)

        # Literature.literature → citation: papers on the strain, not papers citing the record
        for lit in _as_list(literature.get("literature")):
            entry = {}
            if pmid := lit.get("Pubmed-ID"):
                insert_value(output, "pmids", str(pmid))
                entry["pmid"] = str(pmid)
            if d := lit.get("DOI"):
                entry["doi"] = d
            if title := _strip_tags(lit.get("title") or ""):
                entry["name"] = title
            if journal := lit.get("journal"):
                entry["journalName"] = journal
            if year := _to_iso_date(lit.get("year")):
                entry["datePublished"] = year
            if authors := lit.get("authors"):
                authors = [a.strip() for a in str(authors).split(",") if a.strip()]
                if authors:
                    entry["author"] = [{"@type": "Person", "name": a} for a in authors]
            if entry:
                insert_value(output, "citation", {"@type": "ScholarlyArticle", **entry})

        if output.get("pmids"):
            if isinstance(output["pmids"], list):
                output["pmids"] = ", ".join(output["pmids"])

        # Reference → isBasedOn
        for ref in _as_list(references):
            entry = {"@type": "ScholarlyArticle"}
            if authors := ref.get("authors"):
                author_type = "Organization" if str(authors).startswith("Curators of ") else "Person"
                entry["author"] = [{"@type": author_type, "name": authors}]
            if name := ref.get("title") or ref.get("catalogue"):
                entry["name"] = name
            if u := str(ref.get("doi/url") or "").strip():
                entry["url"] = f"https://doi.org/{u}" if str(u).startswith("10.") else u
            if entry:
                entry["@type"] = "CreativeWork"
                insert_value(output, "isBasedOn", entry)

        # Morphology → associatedPhenotype (DefinedTerm-style labels only)
        for cell in _as_list(morphology.get("cell morphology")):
            gs = cell.get("gram stain")
            if gs in ("positive", "negative"):
                insert_value(sample, "associatedPhenotype", {"@type": "DefinedTerm", "name": f"gram {gs}"})
            if shape := cell.get("cell shape"):
                insert_value(sample, "associatedPhenotype", {"@type": "DefinedTerm", "name": shape})
            mot = cell.get("motility")
            if mot == "yes":
                insert_value(sample, "associatedPhenotype", {"@type": "DefinedTerm", "name": "motile"})
            elif mot == "no":
                insert_value(sample, "associatedPhenotype", {"@type": "DefinedTerm", "name": "non-motile"})
            if length := _parse_quantitative_length(cell.get("cell length"), "cell length"):
                insert_value(sample, "associatedPhenotype", length)
        for mc in _as_list(morphology.get("multicellular morphology")):
            if name := mc.get("complex name"):
                insert_value(sample, "associatedPhenotype", {"@type": "DefinedTerm", "name": name})
            if color := mc.get("complex color"):
                insert_value(sample, "associatedPhenotype", {"@type": "DefinedTerm", "name": color})

        if len(sample) > 1:
            output["sample"] = sample

        # The hub maps the names with the bacdive_new tab
        if techniques := _techniques(record):
            output["measurementTechnique"] = [{"@type": "DefinedTerm", "name": name} for name in techniques]

        count += 1
        yield output

    # ndjson.py saves whatever parse() yielded
    if not count:
        raise RuntimeError("BacDive gave no records")
