import datetime
import logging
import re

import dateutil.parser

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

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

def parse_ontology_term(text):
    """
    Parse a string like "water body [ENVO_00000063]" into:
      {"name": "water body", "identifier": "ENVO_00000063"}
    If there are no brackets, returns:
      {"name": "water body"}
    """
    if text is None:
        return None
    m = re.match(r"^(.+?)\s*\[([^\]]+)\]\s*$", text.strip())
    if m:
        return {"@type": "DefinedTerm", "name": m.group(1).strip(), "identifier": m.group(2).strip()}
    return {"@type": "DefinedTerm", "name": text.strip()}


# Source occasionally emits "Homo sapiens [Taxonomy ID: 9606]" as the organism
# name; pull the digits out so they can populate `identifier` directly.
_TAXID_BRACKET = re.compile(r"\s*\[\s*Taxonomy\s+ID\s*:\s*(\d+)\s*\]\s*$", re.IGNORECASE)


def _split_taxonomy_id_bracket(value):
    if not isinstance(value, str):
        return value, None
    m = _TAXID_BRACKET.search(value)
    if m:
        return value[: m.start()].strip(), m.group(1)
    return value.strip(), None


# NODE's missing-value terms (INSDC's, plus NA).
NULL_VALUES = {"not applicable", "not collected", "not provided", "restricted access", "missing", "na", "n/a"}

# NODE sample templates (subjectType) whose organism is the infectious agent, not a host.
INFECTIOUS_AGENT_TEMPLATES = {"Pathogen affecting public health", "Microbe"}

# Organism names that label a sample's source, e.g. "marine metagenome", "eukaryotic plankton environmental sample".
SAMPLE_LABEL_ORGANISM = re.compile(r"metagenome|environmental sample", re.IGNORECASE)


def is_null(value):
    return not value or (isinstance(value, str) and value.strip().casefold() in NULL_VALUES)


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
    lat = lat_deg if lat_dir == 'N' else -lat_deg
    lon = lon_deg if lon_dir == 'E' else -lon_deg
    return lat, lon

def parse_latitude(text):
    """
    Parse a latitude string like "26.60695 N" or "26.60695 S" into a float.
    N is positive, S is negative. Returns None if not parseable.
    """
    if text is None:
        return None
    m = re.match(r"^\s*(\d+(?:\.\d+)?)\s*([NS])\s*$", str(text).strip(), re.IGNORECASE)
    if m:
        value = float(m.group(1))
        if m.group(2).upper() == "S":
            value = -value
        return value
    return None


def parse_longitude(text):
    """
    Parse a longitude string like "118.32417 W" or "118.32417 E" into a float.
    E is positive, W is negative. Returns None if not parseable.
    """
    if text is None:
        return None
    m = re.match(r"^\s*(\d+(?:\.\d+)?)\s*([EW])\s*$", str(text).strip(), re.IGNORECASE)
    if m:
        value = float(m.group(1))
        if m.group(2).upper() == "W":
            value = -value
        return value
    return None


def parse_degrees(text, parse_hemisphere):
    """A signed decimal coordinate, or one with a hemisphere letter ("22.759E") read by parse_hemisphere."""
    try:
        return float(text)
    except ValueError:
        if (degrees := parse_hemisphere(text)) is None:
            raise
        return degrees


def parse_temperature(text):
    """
    Parse a temperature string like "-80℃", "10C", or "10F" into:
      {"@type": "QuantitativeValue", "value": -80, "unitText": "Celsius"}
      {"@type": "QuantitativeValue", "value": 10, "unitText": "Fahrenheit"}
    Returns None if not parseable.
    """
    if text is None:
        return None
    m = re.match(r"^\s*(-?\d+(?:\.\d+)?)\s*(?:°|℃|℉)?\s*([CF])\s*$", str(text).strip(), re.IGNORECASE)
    if not m:
        # handle ℃ / ℉ symbols without a trailing letter
        m = re.match(r"^\s*(-?\d+(?:\.\d+)?)\s*(℃|℉)\s*$", str(text).strip())
    if m:
        raw_unit = m.group(2)
        if raw_unit in ("℃",) or raw_unit.upper() == "C":
            unit = "Celsius"
        else:
            unit = "Fahrenheit"
        return {"@type": "QuantitativeValue", "value": float(m.group(1)), "unitText": unit}
    return None


def parse_weight(text):
    """
    Parse a weight string like "68.8kg" into:
      {"name": "weight", "value": 68.8, "unitText": "kg"}
    Returns None if not parseable.
    """
    if text is None:
        return None
    m = re.match(r"^\s*(\d+(?:\.\d+)?)\s*([a-zA-Z]+)\s*$", str(text).strip())
    if m:
        return {"@type": "QuantitativeValue", "name": "weight", "value": float(m.group(1)), "unitText": m.group(2)}
    else:
        return {"@type": "DefinedTerm", "name": text.strip()}


def parse_height(text):
    """
    Parse a height string like "170cm" into:
      {"name": "height", "value": 170.0, "unitText": "cm"}
    Returns None if not parseable.
    """
    if text is None:
        return None
    m = re.match(r"^\s*(\d+(?:\.\d+)?)\s*([a-zA-Z]+)\s*$", str(text).strip())
    if m:
        return {"@type": "QuantitativeValue", "name": "height", "value": float(m.group(1)), "unitText": m.group(2)}
    return {"@type": "DefinedTerm", "name": text.strip()}


def parse_value_unit(text):
    """
    Parse a generic value+unit string like "5g" into:
      {"value": 5.0, "unitText": "g"}
    Returns None if not parseable.
    """
    if text is None:
        return None
    m = re.match(r"^\s*(-?\d+(?:\.\d+)?)\s*([a-zA-Z]+)\s*$", str(text).strip())
    if m:
        return {"@type": "QuantitativeValue", "value": float(m.group(1)), "unitText": m.group(2)}
    return {"@type": "QuantitativeValue", "name": text.strip()}


def find_age(text):
    """
    Find an age integer in a string.
    Matches patterns like:
      - "age: 60"
      - "age 60"
      - "age-60"
      - "male;age: 20"
      - "60 years old"
    Returns int age or None.
    """
    if text is None:
        return None
    s = str(text).lower()
    # common "age" followed by optional "(years)" then separator/space then number
    m = re.search(
        r"\bage\b\s*(?:\(\s*years?\s*\)\s*)?(?:\s*[:=\-]\s*|\s+)(\d{1,3})\b",
        s,
    )
    if m:
        try:
            return int(m.group(1))
        except ValueError:
            return None
    # fallback: "<number> years old" or "<number> yrs"
    m2 = re.search(r"\b(\d{1,3})\s*(?:years?|yrs?|y)\b", s)
    if m2:
        try:
            return int(m2.group(1))
        except ValueError:
            return None
    return None

def get_samples(get_list_page, table_info, project_id):
    """
    Yield the samples of a project. table_info is the `data` of its getExpAndSampleTable call
    (see node.api_data), and get_list_page(params) returns the `data` of a getExpAndSampleList call.
    """
    if table_info.get("sapTables"):
        for sample_table in table_info["sapTables"]:
            data_type = sample_table.get("type")
            if not data_type:
                logger.warning(f"Skipping sample table with missing type for project {project_id}: {sample_table}")
                continue

            def get_sample_page(page):
                data = get_list_page(
                    {
                        "projectNo": project_id,
                        "type": "sample",
                        "dataType": data_type,
                        "total": 0,
                        "pageNum": page,
                        "pageSize": 100,
                        "sortKey": "sapNo",
                        "sortType": "asc",
                    }
                )
                sap_table_data = data.get("sapTableData") if isinstance(data, dict) else None
                if not isinstance(sap_table_data, dict):
                    raise RuntimeError(
                        f"Unexpected NODE sample response for project {project_id}, "
                        f"data type {data_type!r}, page {page}: {data}"
                    )
                return sap_table_data

            sap_table_data = get_sample_page(1)
            pages = sap_table_data["totalPages"]
            for page in range(1, pages + 1):
                logger.info(f"Crawling sample info page {page} of {pages} for project {project_id}")
                if page > 1:
                    sap_table_data = get_sample_page(page)
                for sap in sap_table_data.get("content", []):
                    yield sap

def parse_sample(sample):
    if _id := sample.get("sapNo"):
        url = f"https://www.biosino.org/node/sample/detail/{_id}"
    else:
        logger.warning(f"Sample missing sapNo: {sample}")
        return None

    output = {
        "@context": "http://schema.org/",
        "@type": "Sample",
        "_id": "node_" + _id.casefold(),
        "identifier": _id,
        "url": url,
        "distribution": [{"@type": "DataDownload", "contentUrl": url}],
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "National Omics Data Encyclopedia (NODE)",
            "url": "https://www.biosino.org/node/home",
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": url,
        },
        "additionalType": "ExperimentalRunSample",
    }

    if name := sample.get("name"):
        insert_value(output, "name", name)

    # The organism is the sample's infectiousAgent in the pathogen and microbe templates, else its species.
    organism_field = "species"
    if sample.get("subjectType") in INFECTIOUS_AGENT_TEMPLATES and not SAMPLE_LABEL_ORGANISM.search(
        str(sample.get("organism") or "")
    ):
        organism_field = "infectiousAgent"
    if identifier := sample.get("taxId"):
        insert_value(output.setdefault(organism_field, {"@type": "DefinedTerm"}), "identifier", identifier)

    if name := sample.get("organism"):
        clean_name, bracket_taxid = _split_taxonomy_id_bracket(name)
        insert_value(output.setdefault(organism_field, {"@type": "DefinedTerm"}), "name", clean_name)
        if bracket_taxid and not sample.get("taxId"):
            insert_value(output.setdefault(organism_field, {"@type": "DefinedTerm"}), "identifier", bracket_taxid)

    if date_created := sample.get("createDate"):
        try:
            date_created = dateutil.parser.parse(date_created).date().isoformat()
            insert_value(output, "dateCreated", date_created)
        except (ValueError, TypeError):
            logger.info(f"Failed to parse dateCreated: {date_created} for sample {_id}")

    if date_modified := sample.get("updateDate"):
        try:
            date_modified = dateutil.parser.parse(date_modified).date().isoformat()
            insert_value(output, "dateModified", date_modified)
        except (ValueError, TypeError):
            logger.info(f"Failed to parse dateModified: {date_modified} for sample {_id}")

    if author := sample.get("submitter"):
        if given_name := author.get("firstName"):
            insert_value(output.setdefault("author", {"@type": "Person"}), "givenName", given_name)
        if family_name := author.get("lastName"):
            insert_value(output.setdefault("author", {"@type": "Person"}), "familyName", family_name)
        if name := author.get("orgName"):
            insert_value(
                output.setdefault("author", {"@type": "Person"}).setdefault("affiliation", {"@type": "Organization"}),
                "name",
                name,
            )

    if name := sample.get("subjectType"):
        insert_value(output, "sampleType", {"@type": "DefinedTerm", "name": name})

    if description := sample.get("description"):
        insert_value(output, "description", description)

    if name := sample.get("tissue"):
        insert_value(output, "anatomicalStructure", {"@type": "DefinedTerm", "name": name})

    if identifier := sample.get("usedIds"):
        if not isinstance(identifier, list):
            identifier = [identifier]
        for id in identifier:
            insert_value(output, "isRelatedTo", {"@type": "CreativeWork", "identifier": id})

    if date_published := sample.get("publicDate"):
        try:
            date_published = dateutil.parser.parse(date_published).date().isoformat()
            insert_value(output, "datePublished", date_published)
        except (ValueError, TypeError):
            logger.info(f"Failed to parse datePublished: {date_published} for sample {_id}")

    if sample_process := sample.get("protocol"):
        insert_value(output, "sampleProcess", sample_process)

    # The collection place: geographic_location names it and the coordinate attributes
    # fill its geo. The NDE schema (2026-11-18) records it as spatialCoverage with
    # locationType "collection"; it dropped locationOfOrigin and itemLocation.
    place = {"@type": "AdministrativeArea", "locationType": "collection"}
    geo = {"@type": "GeoCoordinates"}
    transect = []  # the latitude_/longitude_start and _end points
    if attributes := sample.get("attributes"):
        for key, value in attributes.items():
            if is_null(value):
                continue

            if key in ("host", "host species"):
                clean_value, host_taxid = _split_taxonomy_id_bracket(value)
                host_entry = {"@type": "DefinedTerm", "name": clean_value}
                if host_taxid:
                    host_entry["identifier"] = host_taxid
                insert_value(output, "species", host_entry)
            elif key == "environmental_package":
                insert_value(output, "environmentalSystem", {"@type": "DefinedTerm", "name": value})
            elif key == "host_sex":
                insert_value(output, "sex", value)
            elif key == "host_age":
                if age := find_age(attributes.get("host_age")):
                    insert_value(
                        output,
                        "developmentalStage",
                        {"@type": "QuantitativeValue", "value": age, "unitText": "year"},
                    )
                else:
                    insert_value(output, "developmentalStage", {"@type": "DefinedTerm", "name": value})
            elif key == "env_biome":
                insert_value(output, "environmentalSystem", parse_ontology_term(value))
            elif key == "env_feature":
                insert_value(output, "environmentalSystem", parse_ontology_term(value))
            elif key == "env_material":
                insert_value(output, "environmentalSystem", parse_ontology_term(value))
            elif key == "geographic_location":
                place["name"] = value
            elif key == "latitude":
                if latitude := parse_latitude(value):
                    geo["latitude"] = latitude
            elif key == "longitude":
                if longitude := parse_longitude(value):
                    geo["longitude"] = longitude
            elif key == "sample_collection_date":
                try:
                    value = dateutil.parser.parse(value).date().isoformat()
                    insert_value(output, "dateCollected", value)
                except (ValueError, TypeError):
                    logger.info(f"Failed to parse dateCollected: {value} for sample {_id}")
            elif key == "oxygenation_status_of_sample":
                insert_value(output, "sampleState", value)
            elif key == "sample_processing_method":
                insert_value(output, "sampleProcess", value)
            elif key == "developmental_stage":
                insert_value(output, "developmentalStage", {"@type": "DefinedTerm", "name": value})
            elif key == "sex":
                insert_value(output, "sex", value)
            elif key == "age":
                if age := find_age(value):
                    insert_value(
                        output,
                        "developmentalStage",
                        {"@type": "QuantitativeValue", "value": age, "unitText": "year"},
                    )
                else:
                    insert_value(output, "developmentalStage", {"@type": "DefinedTerm", "name": value})
            elif key == "disease_name":
                insert_value(output, "healthCondition", {"@type": "DefinedTerm", "name": value})
            elif key == "cell_line_name":
                insert_value(output, "cellType", {"@type": "DefinedTerm", "name": value})
            elif key == "cell_type":
                insert_value(output, "cellType", {"@type": "DefinedTerm", "name": value})
            elif key == "breed":
                insert_value(output, "associatedGenotype", value)
            elif key == "molecular_types_extracted_from_samples":
                insert_value(output, "sampleType", {"@type": "DefinedTerm", "name": value})
            elif key == "strain_name":
                insert_value(output, "associatedGenotype", value)
            elif key == "sample_storage_temperature":
                if temp := parse_temperature(value):
                    insert_value(output, "sampleStorageTemperature", temp)
                else:
                    insert_value(output, "sampleStorageTemperature", {"@type": "QuantitativeValue", "name": value})
            elif key == "elevation":
                geo["elevation"] = value
            elif key == "weight":
                insert_value(output, "associatedPhenotype", parse_weight(value))
            elif key == "host_weight":
                insert_value(output, "associatedPhenotype", parse_weight(value))
            elif key == "host_height":
                insert_value(output, "associatedPhenotype", parse_height(value))
            elif key in ("genotype", "karyotype", "disease_molecular_type"):
                insert_value(output, "associatedGenotype", value)
            elif key == "bioproject_accession":
                insert_value(output, "isBasisFor", {"@type": "CreativeWork", "identifier": value})
            elif key == "sample_collection_device":
                insert_value(output, "instrument", {"@type": "DefinedTerm", "name": value})
            elif key == "isolation_source":
                insert_value(output, "keywords", value)
            elif key == "disease_pathological_type":
                insert_value(output, "healthCondition", {"@type": "DefinedTerm", "name": value})
            elif key == "mutation_type":
                insert_value(output, "associatedGenotype", value)
            elif key == "cultivar":
                insert_value(output, "associatedGenotype", value)
            elif key == "lat_lon":
                try:
                    lat, lon = parse_lat_lon(value)
                    if lat is not None and lon is not None:
                        geo["latitude"] = lat
                        geo["longitude"] = lon
                    continue
                except Exception as e:
                    logger.warning(f"Failed to parse latitude and longitude from value '{value}': {e}")
                    continue
            elif key in ("latitude_start", "longitude_start", "longtitude_start"):  # longtitude: NODE's spelling
                if key == "latitude_start":
                    try:
                        point = {"@type": "GeoCoordinates"}
                        latitude = parse_degrees(value, parse_latitude)
                        point["latitude"] = latitude
                        if longitude := attributes.get("longitude_start") or attributes.get("longtitude_start"):
                            point["longitude"] = parse_degrees(longitude, parse_longitude)
                        transect.append(point)
                    except Exception as e:
                        logger.warning(f"Failed to parse latitude_start or longitude_start from value '{value}': {e}")
                        continue
            elif key in ("latitude_end", "longitude_end", "longtitude_end"):
                if key == "latitude_end":
                    try:
                        point = {"@type": "GeoCoordinates"}
                        latitude = parse_degrees(value, parse_latitude)
                        point["latitude"] = latitude
                        if longitude := attributes.get("longitude_end") or attributes.get("longtitude_end"):
                            point["longitude"] = parse_degrees(longitude, parse_longitude)
                        transect.append(point)
                    except Exception as e:
                        logger.warning(f"Failed to parse latitude_end or longitude_end from value '{value}': {e}")
                        continue
            elif key == "altitude":
                # GeoCoordinates has elevation, not altitude; an explicit elevation attribute wins.
                geo.setdefault("elevation", value)
            elif key == "sample_storage_location":
                insert_value(
                    output,
                    "spatialCoverage",
                    {"@type": "AdministrativeArea", "name": value, "locationType": "item location"},
                )
            elif key == "sample_volume_or_weight_for_dna_extraction":
                insert_value(output, "sampleQuantity", parse_value_unit(value))
            elif key == "natural_host":
                insert_value(output, "species", parse_ontology_term(value))
            elif key == "sample_collection_method":
                insert_value(output, "collectionMethod", value)
            elif key == "height":
                insert_value(output, "associatedPhenotype", parse_height(value))
            elif key == "phenotype":
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": value})
            elif key == "age_at_surgery":
                if age := find_age(value):
                    insert_value(
                        output,
                        "developmentalStage",
                        {"@type": "QuantitativeValue", "value": age, "unitText": "year"},
                    )
                else:
                    insert_value(output, "developmentalStage", {"@type": "DefinedTerm", "name": value})
            elif key == "pathogen_type":
                insert_value(output, "infectiousAgent", {"@type": "DefinedTerm", "name": value})
            elif key == "pathogen_subtype":
                insert_value(output, "infectiousAgent", {"@type": "DefinedTerm", "name": value})
            elif key in ("biome", "biome_curated"):  # GOLD ecosystem path, e.g. root:Environmental:Aquatic:Freshwater
                insert_value(output, "environmentalSystem", {"@type": "DefinedTerm", "name": value})
            else:
                insert_value(output, "additionalProperty", {"@type": "PropertyValue", "propertyID": key, "value": value})

    points = ([geo] if len(geo) > 1 else []) + transect  # (geo is more than just its @type)
    if points:
        place["geo"] = points[0] if len(points) == 1 else points
    if len(place) > 2:  # more than its @type and locationType
        insert_value(output, "spatialCoverage", place)

    if cinf := sample.get("calc_info"):
        for key, value in cinf.items():
            if not value:
                continue
            if key == "update_time":
                try:
                    value = dateutil.parser.parse(value).date().isoformat()
                    insert_value(output, "dateModified", value)
                except (ValueError, TypeError):
                    logger.info(f"Failed to parse dateModified from calc_info: {value} for sample {_id}")
            elif key == "exp_type":
                insert_value(output, "keywords", value)
            else:
                insert_value(output, "additionalProperty", {"@type": "PropertyValue", "propertyID": key, "value": value})

    if cattributes := sample.get("customAttr"):
        for key, value in cattributes.items():
            if is_null(value):
                continue
            if key == "phenotype":
                insert_value(output, "associatedPhenotype", {"@type": "DefinedTerm", "name": value})
            elif key in ("host_species", "host species"):
                insert_value(output, "species", {"@type": "DefinedTerm", "name": value})
            elif key == "attributes_cell_line":
                insert_value(output, "cellType", {"@type": "DefinedTerm", "name": value})
            elif key == "breed":
                insert_value(output, "associatedGenotype", value)
            elif key == "natural_host":
                insert_value(output, "species", {"@type": "DefinedTerm", "name": value})
            elif key == "sourceProject":
                insert_value(output, "keywords", value)
            else:
                insert_value(output, "additionalProperty", {"@type": "PropertyValue", "propertyID": key, "value": value})

    return output



def add_aggregate_element(aggregate_element, sample):
    keys = [
        "additionalType",
        "associatedGenotype",
        "associatedPhenotype",
        "anatomicalStructure",
        "anatomicalSystem",
        "cellType",
        "developmentalStage",
        "experimentalPurpose",
        "sampleAvailability",
        "sampleQuantity",
        "sampleState",
        "sampleStorageTemperature",
        "sampleType",
        "sex",
        "url",
    ]

    for key in keys:
        if key in sample:
            insert_value(aggregate_element, key, sample[key])


def add_project_terms(project, sample):
    """Add a sample's species, infectiousAgent, healthCondition and collection place names to its project's record."""
    for key in ("species", "infectiousAgent", "healthCondition"):
        terms = sample.get(key, [])
        for term in terms if isinstance(terms, list) else [terms]:
            insert_value(project, key, dict(term))
    places = sample.get("spatialCoverage", [])
    for place in places if isinstance(places, list) else [places]:
        if place.get("locationType") == "collection" and place.get("name"):
            insert_value(
                project,
                "spatialCoverage",
                {"@type": "AdministrativeArea", "name": place["name"], "locationType": "collection"},
            )





