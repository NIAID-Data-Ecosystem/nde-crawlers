import datetime
import json
import logging
import os
import re
import socket
from pathlib import Path

import dateutil.parser
import xmltodict
from Bio import Entrez
from tenacity import retry, retry_if_not_exception_type, stop_after_attempt, wait_exponential

DEFAULT_TIMEOUT = 30  # seconds
socket.setdefaulttimeout(DEFAULT_TIMEOUT)

GEO_API_KEY = os.environ.get("NCBI_API_KEY")
GEO_EMAIL = os.environ.get("NCBI_EMAIL")
if not GEO_API_KEY or not GEO_EMAIL:
    try:
        import config_local

        GEO_API_KEY = GEO_API_KEY or getattr(config_local, "GEO_API_KEY", None)
        GEO_EMAIL = GEO_EMAIL or getattr(config_local, "GEO_EMAIL", None)
    except ImportError:
        pass

logger = logging.getLogger(__name__)
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s [%(name)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)


if not GEO_API_KEY:
    logger.warning("No NCBI API key found; Entrez requests are limited to 3/sec")
Entrez.email = GEO_EMAIL
Entrez.api_key = GEO_API_KEY


def insert_value(d, key, value):
    if key in d:
        if isinstance(d[key], list) and value not in d[key]:
            d[key].append(value)
        if not isinstance(d[key], list) and d[key] != value:
            d[key] = [d[key], value]
    else:
        d[key] = value


def normalize_key(s: str) -> str:
    s = s.strip().lower()
    # if the key contains no alphabetical letter, treat it as missing
    if not re.search(r"[a-z]", s):
        return None
    s = re.sub(r"\s+", "_", s)
    return s


# Two parse defaults that differ in year, month and day: a part dateutil took from the default
# comes out different between the two parses.
DATE_DEFAULTS = (datetime.datetime(2000, 1, 1), datetime.datetime(2001, 2, 2))


def partial_date(value):
    """`value` as YYYY-MM-DD, YYYY-MM or YYYY, at the precision the source gave; None without a year."""
    try:
        first, second = (dateutil.parser.parse(value, ignoretz=True, default=d) for d in DATE_DEFAULTS)
    except (dateutil.parser.ParserError, ValueError, OverflowError, TypeError):
        return None
    if first.year != second.year:
        return None
    if first.month != second.month:
        return f"{first.year:04d}"
    if first.day != second.day:
        return f"{first.year:04d}-{first.month:02d}"
    return first.date().isoformat()


def parse_lat_lon(s):
    """Assumes format '54 N 20 W' -> (54.0, -20.0)."""
    parts = s.strip().split()
    if len(parts) < 4:
        return None, None
    try:
        lat_deg = float(parts[0])
        lat_dir = parts[1].upper()
        lon_deg = float(parts[2])
        lon_dir = parts[3].upper()
    except ValueError:
        return None, None
    lat = lat_deg if lat_dir == "N" else -lat_deg
    lon = lon_deg if lon_dir == "E" else -lon_deg
    return lat, lon


# @type for the schema objects built from mapping_dict targets. Nested targets are
# looked up by their full path first, then by their parent property.
OBJECT_TYPES = {
    "additionalPhenotype": "DefinedTerm",
    "anatomicalStructure": "DefinedTerm",
    "associatedPhenotype": "DefinedTerm",
    "author": "Organization",
    "cellType": "DefinedTerm",
    "collector": "Organization",
    "collector.name": "Person",
    "developmentalStage": "QuantitativeValue",
    "environmentalSystem": "DefinedTerm",
    "healthCondition": "DefinedTerm",
    "infectiousAgent": "DefinedTerm",
    "isBasedOn": "Sample",
    "isPartOf": "CreativeWork",
    "itemLocation": "AdministrativeArea",
    "locationOfOrigin": "AdministrativeArea",
    "measurementTechnique": "DefinedTerm",
    "sampleQuantity": "QuantitativeValue",
    "sampleStorageTemperature": "QuantitativeValue",
    "sdPublisher": "DataCatalog",
    "species": "DefinedTerm",
    "variableMeasured": "DefinedTerm",
}


def typed_object(target, obj):
    """Add the schema @type for a mapping target such as 'isPartOf' or 'isPartOf.name'."""
    object_type = OBJECT_TYPES.get(target) or OBJECT_TYPES.get(target.split(".")[0])
    if object_type:
        obj["@type"] = object_type
    else:
        logger.warning(f"No @type defined for mapping target: {target}")
    return obj


# The NDE schema (2026-11-18) dropped Sample locationOfOrigin and itemLocation: both are
# now spatialCoverage places told apart by locationType. mapping_dict.json still targets
# the old names, which keep the two roles apart while parsing.
LOCATION_TYPES = {"locationOfOrigin": "collection", "itemLocation": "item location"}


def fold_locations(output):
    """Move the parsed locationOfOrigin / itemLocation places into spatialCoverage.

    One collection place often arrives as separate attributes (geo_loc_name, lat_lon,
    elev), each parsed into its own place; those are merged into one when they agree.
    """
    for field, location_type in LOCATION_TYPES.items():
        places = output.pop(field, None)
        places = places if isinstance(places, list) else [places] if places else []
        for place in merge_places(places):
            insert_value(output, "spatialCoverage", {**place, "locationType": location_type})


def merge_places(places):
    """Merge places into one unless two of them give a field (or a geo field) different values."""
    merged, geo = {}, {}
    for place in places:
        for key, value in place.items():
            target, field_value = (geo, value.items()) if key == "geo" else (merged, [(key, value)])
            for field, item in field_value:
                if target.setdefault(field, item) != item:
                    return places
    if geo:
        merged["geo"] = geo
    return [merged] if merged else []


class EsummaryTooLargeError(Exception):
    """esummary returned the 10MB JSON-size error; retrying won't help — split the range."""


def _is_size_error(records):
    err = records.get("eutilsresult", {}).get("ERROR", "") if isinstance(records, dict) else ""
    return "max size is 10MB" in err or "cannot be transformaed to json" in err


@retry(
    stop=stop_after_attempt(10),
    wait=wait_exponential(multiplier=5, max=60),
    retry=retry_if_not_exception_type(EsummaryTooLargeError),
    reraise=True,
)
def query_acc(term, retstart, retmax):
    handle = Entrez.esearch(db="biosample", term=term, usehistory="y", timeout=DEFAULT_TIMEOUT)
    record = Entrez.read(handle)
    handle.close()
    webenv = record["WebEnv"]
    query_key = record["QueryKey"]
    handle = Entrez.esummary(
        db="biosample",
        query_key=query_key,
        webenv=webenv,
        retmode="json",
        retmax=retmax,
        retstart=retstart,
        timeout=DEFAULT_TIMEOUT,
    )

    records = json.load(handle)
    handle.close()
    if "result" not in records:
        if _is_size_error(records):
            raise EsummaryTooLargeError(f"esummary response over 10MB at retstart={retstart}, retmax={retmax}")
        logger.warning(f"Unexpected esummary response (retstart={retstart}): {records}")
        raise RuntimeError(f"esummary missing 'result' key: {records}")
    return records["result"]


def fetch_range(term, retstart, retmax):
    """Yield record batches for [retstart, retstart+retmax). Recursively splits on 10MB errors."""
    try:
        yield query_acc(term, retstart, retmax)
    except EsummaryTooLargeError as e:
        if retmax <= 1:
            logger.error(f"{e}; single record exceeds 10MB esummary cap, skipping retstart={retstart}")
            return
        half = retmax // 2
        logger.warning(f"{e}; splitting into chunks of {half} and {retmax - half}")
        yield from fetch_range(term, retstart, half)
        yield from fetch_range(term, retstart + half, retmax - half)


def fetch_all_samples():
    """
    Fetch all Accession numbers from NCBI Biosample using Biopython Entrez ESearch with pagination.

    """

    # First, get total count
    handle = Entrez.esearch(db="biosample", term="all[filter]", usehistory="y", timeout=DEFAULT_TIMEOUT)
    record = Entrez.read(handle)
    total = int(record["Count"])
    logger.info(f"Total records to download: {total}")
    handle.close()

    retmax = 500  # max allowed by NCBI for json output
    for retstart in range(0, total, retmax):
        for accs in fetch_range("all[filter]", retstart, retmax):
            yield accs
        if (retstart + retmax) % 10000 == 0:
            logger.info(f"Fetched {retstart + retmax} of {total} records")


def get_all_addtype_records():
    """
    Fetch all Accession IDs from NCBI Biosample filtered by 'human str profile' using Biopython Entrez ESearch with pagination.

    """

    term = "human str profile[Filter]"

    # First, get total count
    handle = Entrez.esearch(db="biosample", term=term, timeout=DEFAULT_TIMEOUT)
    record = Entrez.read(handle)
    total = int(record["Count"])
    logger.info(f"Total records to add biosample type: {total}")
    handle.close()

    retmax = 10000
    idlist = set()
    for retstart in range(0, total, retmax):
        handle = Entrez.esearch(
            db="biosample",
            term=term,
            retmode="json",
            retstart=retstart,
            retmax=retmax,
            timeout=DEFAULT_TIMEOUT,
        )
        record = json.load(handle)
        handle.close()
        idlist.update(record["esearchresult"]["idlist"])
        logger.info(f"Fetched {min(retstart + retmax, total)} of {total} records")
    return idlist


def parse_xml(sample_dict, output, sample_mapping, nde_mapping):
    if cod := sample_dict["BioSample"].get("@access"):
        if cod == "public":
            output["conditionsOfAccess"] = "Open"
        else:
            output["conditionsOfAccess"] = "Restricted"

    attributes = {}
    if a := sample_dict["BioSample"].get("Attributes"):
        if attr_list := a.get("Attribute"):
            if not isinstance(attr_list, list):
                attr_list = [attr_list]
            for attr in attr_list:
                if attr.get("@harmonized_name"):
                    key = attr["@harmonized_name"]
                elif attr.get("@attribute_name"):
                    key = attr["@attribute_name"]

                if value := attr.get("#text"):
                    invalid_values = [
                        "-",
                        "?",
                        "blank",
                        "ignore",
                        "missing",
                        "na",
                        "n/a",
                        "nan",
                        "none",
                        "null",
                        "not applicable",
                        "not appicable",
                        "not collected",
                        "not determined",
                        "not provided",
                        "not recorded",
                        "not recorded",
                        "restricted access",
                        "unspecified",
                        "unk",
                        "unknown",
                    ]
                    if (
                        not attributes.get(key)
                        and value.casefold() not in invalid_values
                        and not value.casefold().startswith("missing:")
                    ):
                        key = normalize_key(key)
                        if key:
                            attributes[key] = value

    # subproperty, field_value is the normalized key, value pair from XML attributes
    # sample_mapping[subproperty] is the mapping info for the output
    # value is either the subproperty itself or the field_value depending on the mapping
    geo = {"@type": "GeoCoordinates"}
    for subproperty, field_value in attributes.items():
        if subproperty in sample_mapping:
            if (
                len(sample_mapping[subproperty].keys()) > 1
                and "locationOfOrigin.geo.latitude" in sample_mapping[subproperty]
            ):
                try:
                    lat, lon = parse_lat_lon(field_value)
                    if lat is not None and lon is not None:
                        geo["latitude"] = lat
                        geo["longitude"] = lon
                        insert_value(output, "locationOfOrigin", {"@type": "AdministrativeArea", "geo": geo})
                        geo = {"@type": "GeoCoordinates"}  # reset geo after inserting
                    continue
                except Exception as e:
                    logger.warning(
                        f"Failed to parse latitude and longitude from value '{field_value}' for subproperty '{subproperty}': {e}"
                    )
                    continue

            for k, v in sample_mapping[subproperty].items():
                value = subproperty if v == "property" else field_value
                if k == "additionalProperty":
                    insert_value(output, k, {"@type": "PropertyValue", "propertyID": subproperty, "value": field_value})
                elif "." in k:
                    key_split = k.split(".")
                    if len(key_split) == 2:
                        parent, child = key_split
                        insert_value(output, parent, typed_object(k, {child: value}))
                    if len(key_split) == 3:
                        parent, child1, child2 = key_split
                        if child2 == "latitude" or child2 == "longitude":
                            try:
                                value = float(value)
                            except ValueError:
                                logger.warning(f"Failed to convert latitude/longitude '{value}' to float for key '{k}'")
                                continue
                        if child2 in ["latitude", "longitude", "elevation", "depth"]:
                            insert_value(geo, child2, value)
                        else:
                            insert_value(output, parent, typed_object(parent, {child1: {child2: value}}))
                elif k == "sampleAvailability":
                    try:
                        value = int(value)
                        value = False if value < 1 else True
                    except ValueError:
                        value = False if value.casefold() in ["false", "no"] else True
                    insert_value(output, k, value)
                else:
                    if k in nde_mapping and nde_mapping[k][0] == "object":
                        insert_value(output, k, typed_object(k, {nde_mapping[k][1]: value}))
                    elif k in nde_mapping and nde_mapping[k][0] == "value":
                        if k in ["dateCollected", "dateModified", "datePublished"]:
                            if k not in output.keys():
                                if date := partial_date(value):
                                    insert_value(output, k, date)
                                else:
                                    logger.warning(f"Error parsing date '{value}'")
                        elif k in ["description"]:
                            if description := output.get("description"):
                                description += " " + value
                            else:
                                description = value
                            output["description"] = description.strip()
                        else:
                            insert_value(output, k, value)
                    else:
                        logger.warning(f"Unmapped nde_mapping property: {k}: {value}")
        else:
            insert_value(
                output,
                "additionalProperty",
                {"@type": "PropertyValue", "propertyID": subproperty, "value": field_value},
            )

    if len(geo) > 1:
        insert_value(output, "locationOfOrigin", {"@type": "AdministrativeArea", "geo": geo})

    fold_locations(output)


# Frequent host names that NCBI Taxonomy lists under one taxon only: (taxon id, scientific name).
HOST_TAXA = {
    "homo sapiens": ("9606", "Homo sapiens"),
    "human": ("9606", "Homo sapiens"),
    "mus musculus": ("10090", "Mus musculus"),
    "house mouse": ("10090", "Mus musculus"),
    "rattus norvegicus": ("10116", "Rattus norvegicus"),
    "bos taurus": ("9913", "Bos taurus"),
    "sus scrofa": ("9823", "Sus scrofa"),
    "pig": ("9823", "Sus scrofa"),
    "sus scrofa domesticus": ("9825", "Sus scrofa domesticus"),
    "gallus gallus": ("9031", "Gallus gallus"),
    "chicken": ("9031", "Gallus gallus"),
    "macaca mulatta": ("9544", "Macaca mulatta"),
    "canis lupus familiaris": ("9615", "Canis lupus familiaris"),
    "dog": ("9615", "Canis lupus familiaris"),
    "felis catus": ("9685", "Felis catus"),
    "ovis aries": ("9940", "Ovis aries"),
    "capra hircus": ("9925", "Capra hircus"),
    "equus caballus": ("9796", "Equus caballus"),
    "danio rerio": ("7955", "Danio rerio"),
    "arabidopsis thaliana": ("3702", "Arabidopsis thaliana"),
    "zea mays": ("4577", "Zea mays"),
    "oryza sativa": ("4530", "Oryza sativa"),
    "triticum aestivum": ("4565", "Triticum aestivum"),
    "solanum lycopersicum": ("4081", "Solanum lycopersicum"),
    "glycine max": ("3847", "Glycine max"),
}


def tidy_species(output):
    """Give a name-only species entry in HOST_TAXA its taxon id, and drop one for a taxon the record already gives."""
    entries = output.get("species")
    entries = entries if isinstance(entries, list) else [entries] if entries else []
    ids = {str(entry["identifier"]) for entry in entries if entry.get("identifier")}
    names = {entry["name"].strip().casefold() for entry in entries if entry.get("identifier") and entry.get("name")}
    kept = []
    for entry in entries:
        if not entry.get("identifier"):
            name = (entry.get("name") or "").strip().casefold()
            if name in names:
                continue
            if taxon := HOST_TAXA.get(name):
                if taxon[0] in ids:
                    continue
                ids.add(taxon[0])
                entry = {"@type": "DefinedTerm", "identifier": taxon[0], "name": taxon[1]}
        kept.append(entry)
    if kept:
        output["species"] = kept[0] if len(kept) == 1 else kept


def build_record(uid, sample, id_list, sample_mapping, nde_mapping):
    """Build one NDE Sample document from an esummary record. Returns None without an accession."""
    if not sample.get("accession"):
        return None
    _id = sample["accession"]
    url = f"https://www.ncbi.nlm.nih.gov/biosample/{uid}"

    # parse at the end
    xml_string = sample.pop("sampledata", None)

    output = {
        "@context": "http://schema.org/",
        "@type": "Sample",
        "_id": _id.casefold(),
        "identifier": _id,
        "url": url,
        "distribution": [{"@type": "DataDownload", "contentUrl": url}],
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "NCBI BioSample",
            "url": "https://www.ncbi.nlm.nih.gov/biosample/",
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": url,
        },
        "additionalType": "ExperimentalRunSample",
    }
    if uid in id_list:
        output["additionalType"] = ["ExperimentalRunSample", "BioSample"]

    if name := sample.get("title"):
        output["name"] = name

    if date := sample.get("date"):
        output["date"] = dateutil.parser.parse(date, ignoretz=True).date().isoformat()

    if date_published := sample.get("publicationdate"):
        output["datePublished"] = dateutil.parser.parse(date_published, ignoretz=True).date().isoformat()

    if date_modified := sample.get("modificationdate"):
        output["dateModified"] = dateutil.parser.parse(date_modified, ignoretz=True).date().isoformat()

    if name := sample.get("organization"):
        output["author"] = {"@type": "Organization", "name": name}

    if sample.get("taxonomy") or sample.get("organism"):
        species = {"@type": "DefinedTerm"}
        if sample.get("taxonomy"):
            species["identifier"] = sample.get("taxonomy")
        if sample.get("organism"):
            species["name"] = sample.get("organism")
        output["species"] = species

    if ids := sample.get("identifiers"):
        alternate_identifiers = []
        for part in ids.split("; "):
            if ":" in part:
                id_type, value = [x.strip() for x in part.split(":", 1)]
                if id_type != "BioSample":
                    alternate_identifiers.append(value)
        if alternate_identifiers:
            output["alternateIdentifier"] = alternate_identifiers

    sample_dict = xmltodict.parse(xml_string) if xml_string else {}
    if sample_dict:
        parse_xml(sample_dict, output, sample_mapping, nde_mapping)
    tidy_species(output)
    return output


def parse():

    with open(Path(__file__).resolve().parent / "nde_mapping.json", "r") as f:
        nde_mapping = json.load(f)
    with open(Path(__file__).resolve().parent / "mapping_dict.json", "r") as f:
        sample_mapping = json.load(f)

    id_list = get_all_addtype_records()

    for sample_list in fetch_all_samples():
        for uid, sample in sample_list.items():
            if uid == "uids":
                continue
            if output := build_record(uid, sample, id_list, sample_mapping, nde_mapping):
                yield output
