import datetime
import logging
import re
import time

import dateutil.parser
import requests
from atcc_crawler import get_atcc_data
from ccug_crawler import get_ccug_data
from jcm_crawler import get_jcm_data
from kctc_crawler import get_kctc_data
from ucccb_crawler import get_ucccb_data

import bacdive

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

SPARQL_URL = "https://sparql.dsmz.de/api/bacdive"
STRAIN_QUERY = (
    "SELECT ?s WHERE { ?s a <https://purl.dsmz.de/schema/Strain> }"
)
BATCH_SIZE = 100    # v2 fetch endpoint cap
SLEEP = 0.05        # seconds between fetch calls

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


def iter_bacdive_records(ids=None, sleep=SLEEP):
    """Yield (bacdive_id, record_dict) for every ID (all of BacDive by default)."""
    if ids is None:
        ids = get_all_bacdive_ids()
    logger.info(f"Fetching BacDive records for {len(ids)} IDs...")
    client = bacdive.BacdiveClient()  # public=True -> no auth
    for i in range(0, len(ids), BATCH_SIZE):
        logger.info(f"Fetching IDs {min(i + BATCH_SIZE, len(ids))} out of {len(ids)}...")
        chunk = ids[i:i + BATCH_SIZE]
        if client.search(id=chunk) == 0:
            continue
        for entry in client.retrieve():
            bid = entry.get("General", {}).get("BacDive-ID")
            yield bid, entry
        time.sleep(sleep)



def _as_list(v):
    """Return a value as a list, or an empty list if None. If the value is already a list, return it unchanged."""
    if v is None:
        return []
    if not isinstance(v, list):
        return [v]
    return v



_LENGTH_RE = re.compile(
    r"^\s*(?P<min>\d+(?:\.\d+)?)(?:\s*-\s*(?P<max>\d+(?:\.\d+)?))?\s*(?P<unit>[µu]m|nm|mm)?\s*$"
)


def _parse_quantitative_length(val, name):
    """Parse 'X[-Y] unit' into a QuantitativeValue-shaped dict, else None."""
    if val is None:
        return None
    m = _LENGTH_RE.match(str(val))
    if not m:
        return None
    entry = {"@type": "CreativeWork", "name": name}
    mn = float(m.group("min"))
    if mx := m.group("max"):
        entry["minValue"] = mn
        entry["maxValue"] = float(mx)
    else:
        entry["value"] = mn
    if unit := m.group("unit"):
        entry["unitText"] = "um" if unit in ("µm", "um") else unit
    return entry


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


def _extract_collection_number(ccn, prefix):
    """Extract the collection-specific identifier from a culture collection string.

    Handles forms like 'ATCC 123', 'ATCC-123', and 'ATCC123'.
    Returns None when no identifier can be extracted.
    """
    raw = str(ccn or "").strip()
    if not raw:
        return None

    match = re.match(rf"(?i)^{re.escape(prefix)}(?:[\s\-_:]+)?(.+)$", raw)
    if match and (identifier := match.group(1).strip()):
        return identifier

    parts = raw.split(None, 1)
    if len(parts) > 1 and parts[1].strip():
        return parts[1].strip()

    return None


_TEMPERATURE_RE = re.compile(r"\s*(\d+(?:\.\d+)?)\s*(\S.*)?$")


def parse_temperature(value, minimum=None, maximum=None):
    """Parse temperature string(s) into a normalized QuantitativeValue dict.

    ``value`` is the main/optimal temperature; optional ``minimum``/``maximum`` add
    minValue/maxValue (UCCCB exposes the three separately). Sources differ in
    spacing and degree glyph ('30°C', '30 ℃', '28ºC'), so the number is pulled out
    with a regex and the unit is normalized to '°C'. Returns {} if nothing parses.
    """
    result = {}
    for key, raw in (("value", value), ("minValue", minimum), ("maxValue", maximum)):
        if raw and (m := _TEMPERATURE_RE.match(str(raw))):
            result[key] = float(m.group(1))
    if not result:
        return {}
    return {"@type": "QuantitativeValue", "unitText": "°C", **result}


def get_sample_state(dsm_number):
    """Return the DSMZ catalogue delivery forms for a DSM number, e.g.
    ['Freeze Dried', 'Active culture on request', 'DNA']. Returns [] if unavailable.

    The delivery forms are not exposed via the strains JSON API (its supplyForms field is
    empty); they live in a static per-strain price fragment on the DSMZ website.
    """
    url = (
        "https://www.dsmz.de/fileadmin/cataloguepriceinformation/"
        f"priceinformation_DSM_{dsm_number}.html"
    )
    try:
        resp = requests.get(url, timeout=20)
    except requests.RequestException as e:
        logger.warning(f"Could not fetch delivery forms for DSM {dsm_number}: {e}")
        return []
    if resp.status_code != 200:
        return []
    m = re.search(r"delivery forms and prices are:(.*?)Price Category", resp.text, re.S)
    block = m.group(1) if m else resp.text
    rows = re.findall(r'<td>([^<]+?)</td>\s*<td[^>]*>&nbsp;</td>\s*<td align="right">', block)
    return [n.strip() for n in rows if n.strip().lower() != "delivery form"]


def parse_dsm(ccn, output):
    """Parse DSMZ catalogue data for a culture collection number (e.g. 'DSM 1234') and insert into the output dict.
        Example:  https://www.dsmz.de/collection/catalogue/details/culture/DSM-14760
                  https://api.strains.dsmz.de/dsm/14760
                  https://api.bacdive.dsmz.de/v2/fetch/100
    """
    dsm_number = _extract_collection_number(ccn, "DSM")
    if not dsm_number:
        logger.warning(f"Could not parse DSM number from culture collection value: {ccn}")
        return

    request_url = f"https://api.strains.dsmz.de/dsm/{dsm_number}"
    try:
        resp = requests.get(request_url, timeout=20)
    except requests.RequestException as e:
        logger.warning(f"Could not fetch DSMZ strains data for {ccn}: {e}")
        return
    if resp.status_code != 200:
        return
    data = resp.json()
    if not _as_list(data.get("collections")):
        return
    included_in_data_catalog = {
        "@type": "DataCatalog",
        "name": "Leibniz-Institute DSMZ",
        "url": "https://www.dsmz.de/",
        "versionDate": datetime.date.today().isoformat(),
        "archivedAt": f"https://www.dsmz.de/collection/catalogue/details/culture/DSM-{dsm_number}",
    }
    insert_value(output, "includedInDataCatalog", included_in_data_catalog)
    item_location = {
        "@type": "AdministrativeArea",
        "name": "Germany",
        "administrativeType": "country",
        "locationType": "item location",
    }
    insert_value(output, "spatialCoverage", item_location)
    if sample_state := get_sample_state(dsm_number):
        insert_value(output, "sampleState", sample_state)
        for state in _as_list(output["sampleState"]):
            if "on request" in state.lower():
                insert_value(output, "creativeWorkStatus", ["Available", "Bespoke"])
                break

    sample_storage = {}

    if growth_temp := _as_list(data.get("growthConditions")):
        if growth_temp[0].get("optimalTemperature") and growth_temp[0].get("minimalTemperature") and growth_temp[0].get("maximalTemperature"):
            sample_storage["@type"] = "QuantitativeValue"
            sample_storage["value"] = growth_temp[0].get("optimalTemperature")
            sample_storage["minValue"] = growth_temp[0].get("minimalTemperature")
            sample_storage["maxValue"] = growth_temp[0].get("maximalTemperature")
            sample_storage["unitText"] = "°C"
        elif test_temp := _as_list(growth_temp[0].get("testsTemperature")):
            sample_storage["@type"] = "QuantitativeValue"
            sample_storage["minValue"] = test_temp[0].get("minimal")
            sample_storage["maxValue"] = test_temp[0].get("maximal")
            sample_storage["unitText"] = "°C"

    if sample_storage:
        insert_value(output, "sampleStorageTemperature", sample_storage)

    insert_value(
        output,
        "usageInfo",
        {"@type": "CreativeWork", "description": "Nagoya Protocol Restrictions"},
    )

    if date := _as_list(data.get("origin")):
        if date[0].get("sampleDate"):
            insert_value(output, "dateCollected", _to_iso_date(date[0].get("sampleDate")))

    output["sampleAvailability"] = True

def parse_kctc(ccn, output):
    kctc_number = _extract_collection_number(ccn, "KCTC")
    if not kctc_number:
        logger.warning(f"Could not parse KCTC number from culture collection value: {ccn}")
        return

    data = get_kctc_data(kctc_number)
    if not data:
        logger.warning(f"Could not fetch KCTC data for {ccn}")
        return
    included_in_data_catalog = {
        "@type": "DataCatalog",
        "name": "Korean Collection for Type Cultures (KCTC)",
        "url": "https://kctc.kribb.re.kr/",
        "versionDate": datetime.date.today().isoformat(),
        "archivedAt": f"https://kctc.kribb.re.kr/collections/view?sn={kctc_number}",
    }
    insert_value(output, "includedInDataCatalog", included_in_data_catalog)
    item_location = {
        "@type": "AdministrativeArea",
        "name": "South Korea",
        "administrativeType": "country",
        "locationType": "item location",
    }
    insert_value(output, "spatialCoverage", item_location)

    insert_value(output, "sampleState", data.get("Price"))

    if sample_storage := parse_temperature(data.get("Temperature")):
        insert_value(output, "sampleStorageTemperature", sample_storage)

    output["sampleAvailability"] = True

    if mta := data.get("MTA Restrictions"):
        insert_value(output, "usageInfo", {"@type": "CreativeWork", "description": mta})
    if data.get("Price"):
        insert_value(output, "creativeWorkStatus", ["Available"])

def parse_jcm(ccn, output):
    jcm_number = _extract_collection_number(ccn, "JCM")
    if not jcm_number:
        logger.warning(f"Could not parse JCM number from culture collection value: {ccn}")
        return

    data = get_jcm_data(jcm_number)
    if not data:
        logger.warning(f"Could not fetch JCM data for {ccn}")
        return
    included_in_data_catalog = {
        "@type": "DataCatalog",
        "name": "Japan Collection of Microorganisms (JCM)",
        "url": "https://www.jcm.riken.jp/",
        "versionDate": datetime.date.today().isoformat(),
        "archivedAt": f"https://www.jcm.riken.jp/cgi-bin/jcm/jcm_number?JCM={jcm_number}",
    }
    insert_value(output, "includedInDataCatalog", included_in_data_catalog)

    item_location = {
        "@type": "AdministrativeArea",
        "name": "Japan",
        "administrativeType": "country",
        "locationType": "item location",
    }
    insert_value(output, "spatialCoverage", item_location)

    if sample_storage := parse_temperature(data.get("Temperature")):
        insert_value(output, "sampleStorageTemperature", sample_storage)

    delivery = []
    if d := data.get("Domestic"):
        delivery.append(f"Domestic: {d}")
    if o := data.get("Overseas"):
        delivery.append(f"Overseas: {o}")
    if delivery:
        insert_value(output, "sampleState", " ".join(delivery))

    insert_value(output, "sampleAvailability", True)

    if data.get("Domestic") or data.get("Overseas"):
        insert_value(output, "creativeWorkStatus", "Available")
    if "culture on request" in data.get("Domestic", "").lower() or "culture on request" in data.get("Overseas", "").lower():
        insert_value(output, "creativeWorkStatus", "Bespoke")

    # JCM's "Source" is the isolation source ("Soil", "Feces of a pig [13187]"), not a place:
    # a sample type, as BacDive's own isolation "sample type" is. Drop JCM's reference number.
    if source := re.sub(r"\s*\[\d+\]\s*$", "", data.get("Source") or "").strip():
        insert_value(output, "sampleType", {"@type": "DefinedTerm", "name": source})

def parse_ccug(ccn, output):
    ccug_number = _extract_collection_number(ccn, "CCUG")
    if not ccug_number:
        logger.warning(f"Could not parse CCUG number from culture collection value: {ccn}")
        return

    data = get_ccug_data(ccug_number)
    if not data:
        logger.warning(f"Could not fetch CCUG data for {ccn}")
        return
    included_in_data_catalog = {
        "@type": "DataCatalog",
        "name": "Culture Collection University of Gothenburg (CCUG)",
        "url": "https://www.ccug.se/",
        "versionDate": datetime.date.today().isoformat(),
        "archivedAt": f"https://www.ccug.se/strain?id={ccug_number}",
    }
    insert_value(output, "includedInDataCatalog", included_in_data_catalog)

    item_location = {
        "@type": "AdministrativeArea",
        "name": "Sweden",
        "administrativeType": "country",
        "locationType": "item location",
    }
    insert_value(output, "spatialCoverage", item_location)

    insert_value(output, "sampleState", "freeze-dried (lyophilized) biomass in sealed glass ampoules")

    sample_storage = {
        "@type": "QuantitativeValue",
        "minValue": 4,
        "maxValue": 8,
        "unitText": "°C",
    }
    insert_value(output, "sampleStorageTemperature", sample_storage)
    insert_value(output, "sampleAvailability", True)
    insert_value(output, "creativeWorkStatus", "Available")
    if spatial_coverage := data.get("Sample Origin"):
        insert_value(
            output,
            "spatialCoverage",
            {"@type": "AdministrativeArea", "name": spatial_coverage, "locationType": "collection"},
        )


def parse_atcc(ccn, output):
    atcc_number = _extract_collection_number(ccn, "ATCC")
    if not atcc_number:
        logger.warning(f"Could not parse ATCC number from culture collection value: {ccn}")
        return

    data = get_atcc_data(atcc_number)
    if not data:
        logger.warning(f"Could not fetch ATCC data for {ccn}")
        return
    included_in_data_catalog = {
        "@type": "DataCatalog",
        "name": "American Type Culture Collection (ATCC)",
        "url": "https://www.atcc.org/",
        "versionDate": datetime.date.today().isoformat(),
        "archivedAt": f"https://www.atcc.org/products/{atcc_number}",
    }
    insert_value(output, "includedInDataCatalog", included_in_data_catalog)

    item_location = {
        "@type": "AdministrativeArea",
        "name": "Worldwide",
        "locationType": "item location",
    }

    insert_value(output, "spatialCoverage", item_location)
    if sample_state := data.get("Product Format"):
        insert_value(output, "sampleState", sample_state)

    if sample_storage := parse_temperature(data.get("Temperature")):
        insert_value(output, "sampleStorageTemperature", sample_storage)

    insert_value(output, "sampleAvailability", True)

    # Permits & Restrictions (list of {title, text}) -> single usageInfo description
    permits = data.get("Permits & Restrictions") or []
    if usage := " ".join(
        ": ".join(part for part in (p.get("title"), p.get("text")) if part)
        for p in permits
    ):
        insert_value(output, "usageInfo", {"@type": "CreativeWork", "description": usage})

    insert_value(output, "creativeWorkStatus", "Available")

    if spatial_coverage := data.get("Geographical isolation"):
        insert_value(
            output,
            "spatialCoverage",
            {"@type": "AdministrativeArea", "name": spatial_coverage, "locationType": "collection"},
        )

def parse_ucccb(ccn, output):
    data = get_ucccb_data(ccn)
    if not data:
        logger.warning(f"Could not fetch UCCCB data for {ccn}")
        return
    included_in_data_catalog = {
        "@type": "DataCatalog",
        "name": "University of Coimbra Bacteria Culture Collection (UCCCB)",
        "url": "https://ucccb.uc.pt/",
        "versionDate": datetime.date.today().isoformat(),
        "archivedAt": f"https://ucccb.uc.pt/strain-details/?detail={ccn}",
    }
    insert_value(output, "includedInDataCatalog", included_in_data_catalog)

    item_location = {
        "@type": "AdministrativeArea",
        "name": "Portugal",
        "administrativeType": "country",
        "locationType": "item location",
    }
    insert_value(output, "spatialCoverage", item_location)

    if sample_storage := parse_temperature(
        data.get("Optimal Temperature(s)"),
        data.get("Minimum Temperature"),
        data.get("Maximum Temperature"),
    ):
        if name := data.get("Preservation Procedures Used"):
            sample_storage["name"] = name
        insert_value(output, "sampleStorageTemperature", sample_storage)

    insert_value(output, "sampleAvailability", True)
    insert_value(output, "creativeWorkStatus", "Available")
    if spatial_coverage := data.get("Country"):
        insert_value(
            output,
            "spatialCoverage",
            {
                "@type": "AdministrativeArea",
                "name": spatial_coverage,
                "administrativeType": "country",
                "locationType": "collection",
            },
        )
    if date := data.get("Date of isolation"):
        insert_value(output, "dateCollected", _to_iso_date(date))


def parse():
    for bid, record in iter_bacdive_records():
        general = record.get("General") or {}
        natc = record.get("Name and taxonomic classification") or {}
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
            "@type": "Sample",
            "_id": f"bacdive_{_id}",
            "identifier": str(_id),
            "url": url,
            "distribution": [{"@type": "DataDownload", "contentUrl": url}],
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Bacterial Diversity Metadatabase (BacDive)",
                "url": "https://bacdive.dsmz.de/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "conditionsOfAccess": "Open",
            "license": "https://creativecommons.org/licenses/by/4.0/",
            "isAccessibleForFree": False
        }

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

        for syn in _as_list((natc.get("LPSN") or {}).get("synonyms")):
            if name := syn.get("synonym"):
                insert_value(output, "infectiousAgent", {"@type": "DefinedTerm", "name": name})

        # Culture-collection numbers → alternateIdentifier; DSM rows → sameAs URL
        ccns = []
        if ccn_str := literature.get("culture collection no."):
            ccns.extend(c.strip() for c in str(ccn_str).split(",") if c.strip())
        if dsm := general.get("DSM-Number"):
            if f"DSM {dsm}" not in ccns:
                ccns.append(f"DSM {dsm}")

        # Matches the BacDive page name: species (first 3 of culture collection nos. + strain designations)
        if species := (natc.get("LPSN") or {}).get("species") or natc.get("species"):
            designations = [d.strip() for d in str(natc.get("strain designation") or "").split(",") if d.strip()]
            strain_ids = list(dict.fromkeys(ccns + designations))[:3]
            output["name"] = f"{species} ({', '.join(strain_ids)})" if strain_ids else species

        for ccn in dict.fromkeys(ccns):
            insert_value(output, "alternateIdentifier", ccn)
            if ccn.upper().startswith("DSM "):
                num = ccn.split(" ", 1)[1].strip()
                insert_value(
                    output,
                    "sameAs",
                    f"https://www.dsmz.de/collection/catalogue/details/culture/DSM-{num}",
                )

            if ccn.upper().startswith("DSM"):
                logger.debug(f"Parsing DSMZ data for {ccn}...")
                parse_dsm(ccn, output)
            if ccn.upper().startswith("KCTC"):
                logger.debug(f"Parsing KCTC data for {ccn}...")
                parse_kctc(ccn, output)
            if ccn.upper().startswith("JCM"):
                logger.debug(f"Parsing JCM data for {ccn}...")
                parse_jcm(ccn, output)
            if ccn.upper().startswith("CCUG"):
                logger.debug(f"Parsing CCUG data for {ccn}...")
                parse_ccug(ccn, output)
            if ccn.upper().startswith("ATCC"):
                logger.debug(f"Parsing ATCC data for {ccn}...")
                parse_atcc(ccn, output)
            if ccn.upper().startswith("UCCCB"):
                logger.debug(f"Parsing UCCCB data for {ccn}...")
                parse_ucccb(ccn, output)

        # Isolation entries (single dict or list)
        for iso in _as_list(isolation_root.get("isolation")):
            if st := iso.get("sample type"):
                insert_value(output, "sampleType", {"@type": "DefinedTerm", "name": st})

            # Where the strain was isolated. The NDE schema (2026-11-18) dropped
            # locationOfOrigin and itemLocation: both are spatialCoverage places now,
            # told apart by locationType (the collections' own places above are "item location").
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
            if d := _to_iso_date(iso.get("isolation date")):
                output.setdefault("dateProcessed", d)
            if d := _to_iso_date(iso.get("sampling date")):
                output.setdefault("dateCollected", d)
            for key in ("enrichment culture composition", "isolation procedure"):
                if val := iso.get(key):
                    insert_value(output, "collectionMethod", val)

        # Isolation source categories → environmentalSystem
        for cat in _as_list(isolation_root.get("isolation source categories")):
            for _, v in cat.items():
                if v:
                    insert_value(output, "environmentalSystem", {"@type": "DefinedTerm", "name": v})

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

        # Literature.literature → citedBy
        for lit in _as_list(literature.get("literature")):
            entry = {"@type": "ScholarlyArticle"}
            if pmid := lit.get("Pubmed-ID"):
                insert_value(output, "pmids", str(pmid))
                entry["pmid"] = str(pmid)
            if d := lit.get("DOI"):
                insert_value(output, "citation", {"@type": "ScholarlyArticle", "doi": d})
                entry["doi"] = d
            if title := lit.get("title"):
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
                entry["@type"] = "ScholarlyArticle"
                insert_value(output, "citedBy", entry)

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
            if u := ref.get("doi/url"):
                entry["url"] = f"https://doi.org/{u}" if str(u).startswith("10.") else u
            if entry:
                entry["@type"] = "CreativeWork"
                insert_value(output, "isBasedOn", entry)

        # Morphology → associatedPhenotype (DefinedTerm-style labels only)
        for cell in _as_list(morphology.get("cell morphology")):
            gs = cell.get("gram stain")
            if gs in ("positive", "negative"):
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": f"gram {gs}"})
            if shape := cell.get("cell shape"):
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": shape})
            mot = cell.get("motility")
            if mot == "yes":
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": "motile"})
            elif mot == "no":
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": "non-motile"})
            if length := _parse_quantitative_length(cell.get("cell length"), "cell length"):
                insert_value(output, "associatedPhenotype", length)
        for mc in _as_list(morphology.get("multicellular morphology")):
            if name := mc.get("complex name"):
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": name})
            if color := mc.get("complex color"):
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": color})

        if isinstance(output.get("includedInDataCatalog"), list):
            output["additionalType"] = "BioSample"

        yield output
