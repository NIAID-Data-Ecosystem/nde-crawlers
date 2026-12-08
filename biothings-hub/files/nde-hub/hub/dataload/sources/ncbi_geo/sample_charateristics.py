import datetime
import math

import dateutil.parser
import regex as re
from utils.sex import _parse_mf_list, extract_sex, find_sex_number_map
from utils.validate import PLACEHOLDER_TERMS

try:
    from config import logger
except ImportError:
    import logging

    logger = logging.getLogger(__name__)


# Two parse defaults that differ in year, month and day: any part dateutil had to
# take from the default comes out different between the two parses.
_DATE_DEFAULTS = (datetime.datetime(2000, 1, 1), datetime.datetime(2001, 2, 2))


def partial_date(value):
    """`value` as YYYY-MM-DD, YYYY-MM or YYYY, at the precision the source gave; None without a year.

    dateutil fills a missing part from today, so the "date: Nov-07" (November
    2007) on GSM568740 would otherwise become November 7 of the current year.
    """
    try:
        first, second = (dateutil.parser.parse(value, ignoretz=True, default=d) for d in _DATE_DEFAULTS)
    except (dateutil.parser.ParserError, ValueError, OverflowError, TypeError):
        return None
    if first.year != second.year:
        return None
    if first.month != second.month:
        return f"{first.year:04d}"
    if first.day != second.day:
        return f"{first.year:04d}-{first.month:02d}"
    return first.date().isoformat()


# JSON-LD @type for each object-valued field in gsm_nde_mapping.json /
# gse_nde_mapping.json, per NDE_schema.jsonld.
NDE_OBJECT_TYPES = {
    "anatomicalStructure": "DefinedTerm",
    "anatomicalSystem": "DefinedTerm",
    "associatedPhenotype": "DefinedTerm",
    "cellType": "DefinedTerm",
    "collector": "Organization",
    "developmentalStage": "DefinedTerm",
    "healthCondition": "DefinedTerm",
    "infectiousAgent": "DefinedTerm",
    "measurementTechnique": "DefinedTerm",
    "sampleQuantity": "QuantitativeValue",
    "sampleType": "DefinedTerm",
    "spatialCoverage": "AdministrativeArea",
    "species": "DefinedTerm",
    "temporalCoverage": "TemporalInterval",
    "variableMeasured": "DefinedTerm",
}

# Fixed properties added to an object field. GEO's only location characteristic,
# geographic_location, is where the sample was collected; the NDE schema (2026-11-18)
# records that as spatialCoverage with locationType "collection" (it dropped locationOfOrigin).
NDE_OBJECT_EXTRAS = {
    "spatialCoverage": {"locationType": "collection"},
}

# Characteristic values that name no term for the field: placeholders and the control
# groups of disease and infection characteristics. GSM records keep them in additionalProperty;
# the GSE sample summary leaves them out.
NON_TERM_VALUES = {
    "cellType": PLACEHOLDER_TERMS,
    "healthCondition": PLACEHOLDER_TERMS | {"untreated", "wild type", "wt"},
    "infectiousAgent": PLACEHOLDER_TERMS | {"no infection", "non-infected", "not infected", "untreated"},
}

# A healthCondition or infectiousAgent value containing one of these words names a control
# or healthy group: "Control (no COVID-19)", "healthy donor", "mock infected".
CONTROL_WORDS = frozenset({"control", "controls", "ctrl", "healthy", "mock", "uninfected"})
CONTROL_FIELDS = ("healthCondition", "infectiousAgent")


def is_non_term(field, value):
    """True when a characteristic value names no term for `field`."""
    value = value.casefold()
    if value in NON_TERM_VALUES.get(field, ()):
        return True
    return field in CONTROL_FIELDS and not CONTROL_WORDS.isdisjoint(re.findall(r"[^\W\d_]+", value))


# Units for the quantity-valued subproperties in mapping_dict.json, used when the
# value itself carries no unit. QuantitativeValue requires unitText.
SAMPLE_QUANTITY_UNITS = {
    "number_of_genes": "genes",
    "number_of_mapped_reads": "reads",
    "number_of_unique_reads_(umi)": "reads",
    "total_number_of_reads": "reads",
}

DEVELOPMENTAL_STAGE_UNITS = {
    "age(years)": "years",
    "age_(days)": "days",
    "age_(month)": "months",
    "age_(weeks)": "weeks",
    "age_(yr)": "years",
    "age_(yrs)": "years",
}

# Above this a GEO characteristic is a typo or an identifier, not a measurement.
# It also keeps every emitted value inside the 8 bytes BSON allows for an int.
MAX_PLAUSIBLE_QUANTITY = 1e12

# Sentinel for a numeric value outside MAX_PLAUSIBLE_QUANTITY.
OUT_OF_RANGE = object()

# Magnitude suffixes GEO submitters write into read counts, e.g. "5.5 M reads".
SAMPLE_QUANTITY_MULTIPLIERS = {
    "K": 1e3,
    "thousand": 1e3,
    "M": 1e6,
    "million": 1e6,
    "G": 1e9,
    "B": 1e9,
    "billion": 1e9,
}


def build_quantity(subproperty, field_value, units):
    """QuantitativeValue for a numeric characteristic.

    Returns None when the value is not numeric, and OUT_OF_RANGE when it is
    numeric but too large to be a real measurement.
    """
    match = re.match(r"\s*([+-]?[\d,]*\.?\d+(?:[eE][+-]?\d+)?)\s*(.*)$", str(field_value))
    if not match:
        return None
    try:
        number = float(match.group(1).replace(",", ""))
    except (ValueError, OverflowError):
        return OUT_OF_RANGE

    unit = match.group(2).strip()
    if multiplier := SAMPLE_QUANTITY_MULTIPLIERS.get(unit.split()[0] if unit else ""):
        number *= multiplier
        unit = unit.split(maxsplit=1)[1].strip() if " " in unit else ""

    if not math.isfinite(number) or abs(number) > MAX_PLAUSIBLE_QUANTITY:
        return OUT_OF_RANGE

    d = {"@type": "QuantitativeValue", "value": int(number) if number.is_integer() else number}
    if unit := (unit or units.get(subproperty)):
        d["unitText"] = unit
    return d


def as_additional_property(output, subproperty, field_value):
    insert_value(
        output,
        "additionalProperty",
        {"@type": "PropertyValue", "propertyID": subproperty, "value": field_value},
    )


def insert_value(d, key, value):
    if key in d:
        if isinstance(d[key], list) and value not in d[key]:
            d[key].append(value)
        if not isinstance(d[key], list) and d[key] != value:
            d[key] = [d[key], value]
    else:
        d[key] = value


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


def apply_heuristics(subproperty, value):
    # Every branch below is a string operation.
    if not isinstance(value, str):
        return None
    if subproperty == "sex":
        if value.startswith("m") and not _parse_mf_list(value):
            if find_age(value):
                return "Male", {"value": find_age(value), "unitText": "year"}
        if value.startswith("f") and not _parse_mf_list(value):
            if find_age(value):
                return "Female", {"value": find_age(value), "unitText": "year"}
    if subproperty == "sex/age":
        m = re.match(r"^\s*([mf])\s*/\s*(\d{1,3})\s*$", value)
        if m:
            sex = "Male" if m.group(1) == "m" else "Female"
            try:
                age = int(m.group(2))
            except ValueError:
                age = None
            if age:
                return sex, {"value": age, "unitText": "year"}
            else:
                return sex

    if subproperty == "sex-age":
        m = re.match(r"^\s*([mf])\s*-\s*(\d{1,3})\s*$", value)
        if m:
            sex = "Male" if m.group(1) == "m" else "Female"
            try:
                age = int(m.group(2))
            except ValueError:
                age = None
            if age:
                return sex, {"value": age, "unitText": "year"}
            else:
                return sex

    if subproperty == "sex/mating type":
        # leading sex token like: "f; age:24 to 28 weeks;"
        m_sex = re.match(r"^\s*([mf])\b", value)
        if not m_sex:
            return None
        sex = "Male" if m_sex.group(1) == "m" else "Female"

        def _normalize_unit(u: str) -> str:
            u = (u or "").lower()
            if u in {"wk", "wks"} or u.startswith("week"):
                return "weeks"
            if u in {"mo", "mos"} or u.startswith("month"):
                return "months"
            if u in {"y", "yr", "yrs"} or u.startswith("year"):
                return "years"
            return u

        # specifically: has "age" and "to" (range), with weeks/months/years
        m_range = re.search(
            r"\bage\b[^0-9]*?(\d{1,3})\s*to\s*(\d{1,3})\s*" r"(weeks?|wks?|wk|months?|mos?|mo|years?|yrs?|yr|y)\b",
            value,
        )
        if m_range:
            minv = int(m_range.group(1))
            maxv = int(m_range.group(2))
            unit = _normalize_unit(m_range.group(3))
            return sex, {
                "minValue": minv,
                "maxValue": maxv,
                "unitText": unit,
            }

        else:
            return sex

    return None


_SEX_CACHE = {}
_SEX_CACHE_MAPPING = None

# Subproperty names parse_sex recognizes. Module-level frozenset: this is tested
# once per sample characteristic, and rebuilding a list here dominated the call.
_SEX_SUBPROPERTIES = frozenset(
    {
        "sex   male=1;female=2",
        "sex  (f /m)",
        "sex (0 = female, 1 = male)",
        "sex (0-female 1-male)",
        "sex (0-male 1-female)",
        "sex (0=f;1=m)",
        "sex (0=female, 1=male)",
        "sex (0=females; 1=male)",
        "sex (0=m)",
        "sex (0=male, 1=female)",
        "sex (1 - male, 2 - female)",
        "sex (1= female, 2= male)",
        "sex (1=male,2=female)",
        "sex (1=male;_2=female)",
        "sex (1=woman; 0=man)",
        "sex (clinical gender)",
        "sex (f=female, m=male)",
        "sex (female/male)",
        "sex (female=0 male=1)",
        "sex (female=0, male=1)",
        "sex (female=1, male=0)",
        "sex (fetal)",
        "sex (gender)",
        "sex (h. sapiens)",
        "sex (inferred_from_sequencing_data)",
        "sex (m, male; f, female)",
        "sex (m/f)",
        "sex (m=male, f=female)",
        "sex (m=male; f=female)",
        "sex (male.1_female.2)",
        "sex (male/female)",
        "sex (male= 1, female=2)",
        "sex (self-reported)",
        "sex (singleton or multiplexed)",
        "sex 3",
        "sex and age",
        "sex assigned_at_birth",
        "sex at_birth",
        "sex by xist counts",
        "sex chromosome complement",
        "sex chromosome ploidy",
        "sex chromosome",
        "sex chromosomes",
        "sex composition",
        "sex cv",
        "sex from y chromosome gene expression",
        "sex id",
        "sex known",
        "sex of chicken",
        "sex of child",
        "sex of mice",
        "sex of patient",
        "sex of the mice",
        "sex ontology",
        "sex predicted",
        "sex type",
        "sex_(1 = female, 0 = male)",
        "sex_age",
        "sex-age",
        "sex_chry",
        "sex_code",
        "sex_dscrp",
        "sex_nomorph",
        "sex_ontology",
        "sex_predicted",
        "sex_recipient",
        "sex, 1=m, 2=f",
        "sex,strain",
        "sex; female=1, male=2",
        "sex",
        "sex(0=female, 1=male)",
        "sex/age",
        "sex/genotype",
        "sex/germline",
        "sex/karyotype",
        "sex/mating type",
        "sex/pregnancy status",
        "sex/stage",
        "sexe",
        "sexo",
        "sexual phenotype",
    }
)


def _copy_sex_result(result):
    """Copy the mutable parts of a parse_sex result so callers cannot edit the cache."""
    if isinstance(result, tuple):
        return tuple(_copy_sex_result(part) for part in result)
    if isinstance(result, list):
        return list(result)
    if isinstance(result, dict):
        return dict(result)
    return result


def parse_sex(subproperty, value, mapping):
    """Memoizing wrapper around _parse_sex.

    Characteristic strings repeat across the samples of a series, and _parse_sex
    costs ~48us for a "sex" subproperty. The cache is keyed on the arguments that
    vary; a change of `mapping` identity resets it.
    """
    global _SEX_CACHE_MAPPING

    if mapping is not _SEX_CACHE_MAPPING:
        _SEX_CACHE.clear()
        _SEX_CACHE_MAPPING = mapping

    try:
        key = (subproperty, value)
        hash(key)
    except TypeError:
        return _parse_sex(subproperty, value, mapping)

    if key not in _SEX_CACHE:
        _SEX_CACHE[key] = _parse_sex(subproperty, value, mapping)
    return _copy_sex_result(_SEX_CACHE[key])


def _parse_sex(subproperty, value, mapping):
    """Parses the sex from the given subproperty and value.
    Returns either:
      - Tuple of (sex, developmentalStage dict)
      - sex string e.g. "Female"
      - List of sex strings e.g. ["Male", "Female"]
      - None if unable to parse
    """
    subproperty = subproperty.strip().lower()
    if isinstance(value, str):
        value = value.strip().lower()

    # GEO submitters use "gender" as often as "sex".
    if subproperty == "gender":
        subproperty = "sex"

    if subproperty not in _SEX_SUBPROPERTIES:
        return None

    if subproperty in ["sex", "sex/age", "sex-age", "sex/mating type"]:
        sex = apply_heuristics(subproperty, value)
        if sex:
            return sex

    if sex_map := find_sex_number_map(subproperty, ["=", "-", "."]):
        try:
            idx = int(value)
            sex = sex_map.get(idx)
            if sex:
                return sex
        except (ValueError, TypeError):
            pass

    return extract_sex(value, mapping)


def parse_sample_characteristics(output, value, sample_mapping, nde_mapping, sex_mapping):
    values = value if isinstance(value, list) else [value]
    for v in values:
        # Split by ":", strip whitespace, and only split on the first ":"
        parts = [p.strip() for p in v.split(":", 1)]
        if len(parts) != 2:
            logger.warning(f"Invalid sample characteristic format: {v}")
            continue

        subproperty, field_value = parts[0], parts[1]

        sex = parse_sex(subproperty, field_value, sex_mapping)
        if isinstance(sex, tuple):
            if sex[0] and isinstance(sex[0], list):
                for s in sex[0]:
                    insert_value(output, "sex", s)
            else:
                insert_value(output, "sex", sex[0])
            if sex[1]:
                insert_value(output, "developmentalStage", sex[1])
        elif sex and isinstance(sex, list):
            for s in sex:
                insert_value(output, "sex", s)
        elif sex:
            insert_value(output, "sex", sex)

        if sex:
            continue  # Skip further

        subproperty = re.sub(r"\s+", "_", subproperty.strip().lower())
        if subproperty in sample_mapping:
            k, v = sample_mapping[subproperty]
            if v == "subproperty":
                # k receives only the tag name; keep the value as well.
                as_additional_property(output, subproperty, field_value)
            if v:
                v = subproperty if v == "subproperty" else field_value
                if k in nde_mapping and nde_mapping[k][0] == "object":
                    if is_non_term(k, v):
                        as_additional_property(output, subproperty, v)
                        continue
                    if k == "sampleQuantity":
                        d = build_quantity(subproperty, v, SAMPLE_QUANTITY_UNITS)
                        if d is None or d is OUT_OF_RANGE:
                            logger.warning(f"Unusable sampleQuantity '{subproperty}': {v}")
                            as_additional_property(output, subproperty, v)
                            continue
                        d["name"] = subproperty
                    elif k == "developmentalStage":
                        # A numeric age is a quantity; a named stage stays a term.
                        d = build_quantity(subproperty, v, DEVELOPMENTAL_STAGE_UNITS)
                        if d is OUT_OF_RANGE:
                            logger.warning(f"Implausible developmentalStage '{subproperty}': {v}")
                            as_additional_property(output, subproperty, v)
                            continue
                        if d is None:
                            d = {"@type": "DefinedTerm", nde_mapping[k][1]: v}
                    else:
                        d = {
                            "@type": NDE_OBJECT_TYPES.get(k, "PropertyValue"),
                            nde_mapping[k][1]: v,
                            **NDE_OBJECT_EXTRAS.get(k, {}),
                        }
                    insert_value(output, k, d)
                elif k in nde_mapping and nde_mapping[k][0] == "value":
                    if k == "date":
                        if not output.get("date"):
                            if date := partial_date(v):
                                insert_value(output, k, date)
                            else:
                                logger.warning(f"Error parsing date '{v}'")
                    else:
                        insert_value(output, k, v)
                else:
                    logger.warning(f"Unmapped nde_mapping property: {k}")
            else:
                as_additional_property(output, subproperty, field_value)

        else:
            logger.warning(f"Unmapped sample characteristic subproperty: {subproperty}")

        if (description := output.get("description")) and isinstance(description, list):
            output["description"] = " ".join(map(str, description))


def parse_series_sample_characteristics(output, value, sample_mapping, nde_mapping, sex_mapping):
    values = value if isinstance(value, list) else [value]
    for v in values:
        # Split by ":", strip whitespace, and only split on the first ":"
        parts = [p.strip() for p in v.split(":", 1)]
        if len(parts) != 2:
            logger.warning(f"Invalid sample characteristic format: {v}")
            continue

        subproperty, field_value = parts[0], parts[1]

        sex = parse_sex(subproperty, field_value, sex_mapping)
        if isinstance(sex, tuple):
            if sex[0] and isinstance(sex[0], list):
                for s in sex[0]:
                    insert_value(output, "sex", s)
            else:
                insert_value(output, "sex", sex[0])
            if sex[1]:
                insert_value(output, "developmentalStage", sex[1])
        elif sex and isinstance(sex, list):
            for s in sex:
                insert_value(output, "sex", s)
        elif sex:
            insert_value(output, "sex", sex)

        if sex:
            continue  # Skip further

        subproperty = re.sub(r"\s+", "_", subproperty.strip().lower())
        if subproperty in sample_mapping:
            k, v = sample_mapping[subproperty]
            if v:
                v = subproperty if v == "subproperty" else field_value
                if k in nde_mapping and nde_mapping[k][0] == "object":
                    if is_non_term(k, v):
                        continue
                    if k == "sampleQuantity":
                        d = build_quantity(subproperty, v, SAMPLE_QUANTITY_UNITS)
                        if d is None or d is OUT_OF_RANGE:
                            logger.warning(f"Unusable sampleQuantity '{subproperty}': {v}")
                            continue
                        d["name"] = subproperty
                    elif k == "developmentalStage":
                        # A numeric age is a quantity; a named stage stays a term.
                        d = build_quantity(subproperty, v, DEVELOPMENTAL_STAGE_UNITS)
                        if d is OUT_OF_RANGE:
                            logger.warning(f"Implausible developmentalStage '{subproperty}': {v}")
                            continue
                        if d is None:
                            d = {"@type": "DefinedTerm", nde_mapping[k][1]: v}
                    else:
                        d = {
                            "@type": NDE_OBJECT_TYPES.get(k, "PropertyValue"),
                            nde_mapping[k][1]: v,
                            **NDE_OBJECT_EXTRAS.get(k, {}),
                        }
                    insert_value(output, k, d)
                elif k in nde_mapping and nde_mapping[k][0] == "value":
                    insert_value(output, k, v)
        else:
            logger.warning(f"Unmapped sample characteristic subproperty: {subproperty}")
