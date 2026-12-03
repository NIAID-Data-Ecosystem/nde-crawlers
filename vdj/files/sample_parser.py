import copy
import datetime
import json
import logging
import re

# Drop serology results like "Cytomegalovirus +" / "Cytomegalovirus -" — these
# come from VDJServer as healthCondition values but represent seropositivity,
# not a disease, so the standardizer can't resolve them.
_SEROLOGY_SUFFIX = re.compile(r"\s+[+\-]\s*$")
from decimal import Decimal, InvalidOperation

from dataset_parser import AIRR_VARIABLES
from parser_utils import _add_unique_dict, _add_unique_value, _ensure_list, _iter_string_values, _sanitize_identifier

logger = logging.getLogger("nde-logger")

BIOSAMPLE = re.compile(r"SAM[NED][A-Z]?\d+")
# An SRA/ENA/DDBJ run, as in "SRR10600326" or "SRR10600326.sra_1".
SEQUENCING_RUN = re.compile(r"[SED]RR\d+")
# Study-level fields every Sample of the study shares.
STUDY_FIELDS = ("author", "datePublished", "dateModified", "keywords")

GENERIC_VERSION_RE = re.compile(
    r"^(?:v(?:ersion)?\s*)?\d+(?:[._-]\d+)*$",
    re.IGNORECASE,
)

def is_generic_version_string(value: str) -> bool:
    value = value.strip()
    return bool(GENERIC_VERSION_RE.fullmatch(value))

def _build_sample_record(
    samples,
    dataset_record,
    dataset_identifier,
    dataset_url,
    dataset_name,
    repertoire_id=None,
    subjects=None,
    repertoire=None,
):
    if not samples:
        return None
    repertoire = repertoire or {}

    dataset_identifier = dataset_identifier or _sanitize_identifier(dataset_record.get("_id"), fallback="dataset")
    dataset_record_id = dataset_record.get("_id") or _sanitize_identifier(dataset_identifier, fallback="dataset")

    if repertoire_id:
        rep_slug = _sanitize_identifier(repertoire_id, fallback="repertoire")
        record_id = f"{dataset_record_id}_samples_{rep_slug}"
        identifier = f"{dataset_identifier}_sample_{rep_slug}"
        display_name_source = dataset_name or dataset_identifier or "Sample"
        display_name = f"{display_name_source} ({repertoire_id})"
    else:
        record_id = f"{dataset_record_id}_samples"
        identifier = f"{dataset_identifier}_sample"
        display_name = dataset_name or dataset_identifier or "Sample"

    sample_record = {
        "_id": record_id,
        "@type": "Sample",
        "additionalType": "ExperimentalRunSample",
        "identifier": identifier,
        "name": display_name,
        "url": dataset_url,
        "isBasisFor": {
            "@type": "Dataset",
            "identifier": dataset_identifier,
            "url": dataset_url,
        },
    }

    if dataset_name:
        sample_record["isBasisFor"]["name"] = dataset_name

    if dataset_record.get("includedInDataCatalog"):
        sample_record["includedInDataCatalog"] = copy.deepcopy(dataset_record["includedInDataCatalog"])
    if dataset_record.get("conditionsOfAccess"):
        sample_record["conditionsOfAccess"] = dataset_record["conditionsOfAccess"]
    if dataset_record.get("isAccessibleForFree") is not None:
        sample_record["isAccessibleForFree"] = dataset_record["isAccessibleForFree"]
    # The Dataset's variableMeasured also lists every other subject's race,
    # ethnicity and disease stage; this Sample adds its own subject's below.
    sample_record["variableMeasured"] = copy.deepcopy(AIRR_VARIABLES)
    for field in STUDY_FIELDS:
        if dataset_record.get(field):
            sample_record[field] = copy.deepcopy(dataset_record[field])
    if isinstance(name := repertoire.get("repertoire_name"), str) and name.strip():
        sample_record["name"] = f"{dataset_name or dataset_identifier} ({name.strip()})"
    if isinstance(description := repertoire.get("repertoire_description"), str) and description.strip():
        sample_record["description"] = description.strip()
    if dataset_record.get("license"):
        sample_record["license"] = dataset_record["license"]
    if dataset_record.get("usageInfo"):
        sample_record["usageInfo"] = copy.deepcopy(dataset_record["usageInfo"])
    if dataset_record.get("measurementTechnique"):
        sample_record["measurementTechnique"] = copy.deepcopy(dataset_record["measurementTechnique"])

    def _split_defined_term_set(identifier):
        if not isinstance(identifier, str):
            return None
        text = identifier.strip()
        if ":" not in text:
            return None
        prefix = text.split(":", 1)[0].strip()
        return prefix or None

    def _as_defined_term(entry):
        if not isinstance(entry, dict):
            return None
        cleaned = {k: v for k, v in entry.items() if v not in (None, "", [], {}, set())}
        if not cleaned:
            return None
        identifier = cleaned.get("identifier")
        name = cleaned.get("name")

        out = {"@type": "DefinedTerm"}
        if identifier is not None:
            out["identifier"] = identifier
            term_set = _split_defined_term_set(identifier)
            if term_set:
                out["inDefinedTermSet"] = term_set
        if name is not None:
            out["name"] = name
        if cleaned.get("description") is not None:
            out["description"] = cleaned["description"]
        return out

    def _dedupe_prefer_identified(entries):
        """Drop duplicates where one entry is just the label of an identified entry."""
        if not entries:
            return []

        by_name = {}
        fallbacks = []

        for entry in entries:
            if not isinstance(entry, dict):
                continue
            name = entry.get("name")
            identifier = entry.get("identifier")
            key = name.strip().lower() if isinstance(name, str) and name.strip() else None
            if key is None:
                fallbacks.append(entry)
                continue

            existing = by_name.get(key)
            if existing is None:
                by_name[key] = entry
                continue

            existing_has_id = bool(existing.get("identifier"))
            current_has_id = bool(identifier)

            # Prefer the identified term over label-only.
            if current_has_id and not existing_has_id:
                by_name[key] = entry
            elif existing_has_id and not current_has_id:
                continue
            else:
                # If both have ids (or both don't), keep the richer one.
                if len(entry.keys()) > len(existing.keys()):
                    by_name[key] = entry

        results = list(by_name.values()) + fallbacks
        # Stabilize order
        def _sort_key(x):
            if isinstance(x, dict):
                return str(x.get("name") or x.get("identifier") or json.dumps(x, sort_keys=True, default=str))
            return str(x)

        results.sort(key=_sort_key)
        return results

    def _normalize_defined_term_list(entries):
        deduped = _dedupe_prefer_identified(entries)
        normalized = []
        seen = set()
        for entry in deduped:
            term = _as_defined_term(entry)
            if not term:
                continue
            key = tuple(sorted((k, v) for k, v in term.items() if v not in (None, "")))
            if key in seen:
                continue
            seen.add(key)
            normalized.append(term)
        return normalized

    def _infer_agent_type(agent):
        if not isinstance(agent, dict):
            return None
        if agent.get("@type"):
            return agent
        # Per spec request: if affiliation exists treat as Organization.
        if agent.get("affiliation") is not None:
            agent["@type"] = "Organization"
        else:
            agent["@type"] = "Person"
        return agent

    def _normalize_temporal_coverage(entries):
        normalized = []
        for entry in _ensure_list(entries):
            if not isinstance(entry, dict):
                continue
            cleaned = {k: v for k, v in entry.items() if v not in (None, "", [], {}, set())}
            if not cleaned:
                continue
            cleaned.setdefault("@type", "TemporalInterval")
            normalized.append(cleaned)
        return normalized

    def _normalize_distribution(entries):
        normalized = []
        for entry in _ensure_list(entries):
            if not isinstance(entry, dict):
                continue
            cleaned = {k: v for k, v in entry.items() if v not in (None, "", [], {}, set())}
            if not cleaned:
                continue
            cleaned.setdefault("@type", "DataDownload")
            normalized.append(cleaned)
        return normalized

    def _normalize_quantitative_values(entries):
        normalized = []
        for entry in _ensure_list(entries):
            if not isinstance(entry, dict):
                continue
            cleaned = {k: v for k, v in entry.items() if v not in (None, "", [], {}, set())}
            if not cleaned:
                continue
            cleaned.setdefault("@type", "QuantitativeValue")
            normalized.append(cleaned)
        return normalized

    def _normalize_variable_measured(entries):
        normalized = []
        for entry in _ensure_list(entries):
            if not isinstance(entry, dict):
                continue
            cleaned = {k: v for k, v in entry.items() if v not in (None, "", [], {}, set())}
            if not cleaned:
                continue
            if cleaned.get("identifier") is not None and not cleaned.get("@type"):
                cleaned["@type"] = "DefinedTerm"
            normalized.append(cleaned)
        return normalized

    def _normalize_measurement_techniques(entries):
        normalized = []
        for entry in _ensure_list(entries):
            if isinstance(entry, dict):
                cleaned = {k: v for k, v in entry.items() if v not in (None, "", [], {}, set())}
                if not cleaned:
                    continue
                identifier = cleaned.get("identifier")
                name = cleaned.get("name")
                description = cleaned.get("description")

                if identifier is not None:
                    term = _as_defined_term(cleaned)
                    if term:
                        normalized.append(term)
                    continue

                # Heuristic: if it's essentially unstructured narrative, model as CreativeWork.
                text_blob = None
                if isinstance(name, str) and len(name.strip()) > 200 and description is None:
                    text_blob = name.strip()
                elif isinstance(description, str) and len(description.strip()) > 0 and name is None:
                    text_blob = description.strip()

                if text_blob:
                    normalized.append({"@type": "DefinedTerm", "name": "library preparation", "description": text_blob})
                    continue

                # Default: treat as a DefinedTerm-like entry with optional description.
                term = _as_defined_term(cleaned)
                if term:
                    normalized.append(term)
            elif isinstance(entry, str) and entry.strip():
                normalized.append({"@type": "DefinedTerm", "name": entry.strip()})

        # Dedupe
        seen = set()
        out = []
        for item in normalized:
            key = tuple(sorted((k, v) for k, v in item.items() if v not in (None, "")))
            if key in seen:
                continue
            seen.add(key)
            out.append(item)
        return out

    sample_objects = []
    sample_seen_keys = set()
    anatomical_structures = []
    anatomical_seen = set()
    collectors = []
    collectors_seen = set()
    collection_methods = []
    collection_methods_seen = set()
    sample_processes = []
    sample_processes_seen = set()
    sample_states = []
    sample_states_seen = set()
    sample_types = []
    sample_types_seen = set()
    measurement_techniques = []
    measurement_techniques_seen = set()
    phenotypes = []
    phenotypes_seen = set()
    species_entries = []
    species_seen = set()
    cell_types = []
    cell_types_seen = set()
    temporal_coverages = []
    temporal_seen = set()
    health_conditions = []
    health_conditions_seen = set()
    distribution_entries = []
    distribution_seen = set()
    instruments = []
    instruments_seen = set()
    dates_processed = []
    dates_seen = set()
    alternate_identifiers = []
    alternate_ids_seen = set()
    sample_quantities = []
    quantity_seen = set()
    quantity_warning_tracker = set()
    extra_variables = []
    extra_variables_seen = set()
    developmental_stages = []
    developmental_seen = set()
    spatial_coverages = []
    spatial_seen = set()
    associated_genotypes = []
    associated_genotypes_seen = set()
    subject_sexes = []
    subject_sexes_seen = set()

    def add_anatomical(identifier=None, name=None):
        _add_unique_dict(anatomical_structures, anatomical_seen, {"identifier": identifier, "name": name})

    def add_collector(name):
        if name:
            _add_unique_dict(collectors, collectors_seen, {"name": name})

    def add_collection_method(value):
        if value:
            _add_unique_value(collection_methods, collection_methods_seen, value)

    def add_sample_process(value):
        if value:
            _add_unique_value(sample_processes, sample_processes_seen, value)

    def add_sample_state(value):
        if value:
            _add_unique_value(sample_states, sample_states_seen, value)

    def add_sample_type(value):
        if value:
            _add_unique_dict(sample_types, sample_types_seen, {"name": value})

    def add_measurement(name=None, description=None):
        entry = {"@type": "DefinedTerm", "name": name, "description": description}
        _add_unique_dict(measurement_techniques, measurement_techniques_seen, entry)

    def add_phenotype(value):
        if value:
            _add_unique_dict(phenotypes, phenotypes_seen, {"name": value})

    def add_species(identifier=None, name=None):
        _add_unique_dict(species_entries, species_seen, {"identifier": identifier, "name": name})

    def add_cell_type(identifier=None, name=None):
        _add_unique_dict(cell_types, cell_types_seen, {"identifier": identifier, "name": name})

    def add_temporal(name=None, duration=None):
        _add_unique_dict(temporal_coverages, temporal_seen, {"name": name, "duration": duration})

    def add_health_condition(name, identifier=None):
        if isinstance(name, str) and _SEROLOGY_SUFFIX.search(name):
            return
        entry = {"@type": "DefinedTerm", "name": name, "identifier": identifier}
        _add_unique_dict(health_conditions, health_conditions_seen, entry)

    def add_distribution(entry):
        _add_unique_dict(distribution_entries, distribution_seen, entry)

    def add_instrument(value):
        if not value:
            return
        if isinstance(value, str):
            value = value.strip()
            if not value:
                return
        entry = {"@type": "DefinedTerm", "name": value}
        _add_unique_dict(instruments, instruments_seen, entry)

    def normalize_date(value):
        # Normalize various external date formats to YYYY-MM-DD for consistency.
        if isinstance(value, datetime.datetime):
            return value.date().isoformat()
        if isinstance(value, datetime.date):
            return value.isoformat()
        if not isinstance(value, str):
            return None
        text = value.strip()
        if not text:
            return None

        candidates = [text]
        if " " in text:
            candidates.append(text.split(" ", 1)[0])

        formats = [
            "%Y-%m-%d",
            "%Y/%m/%d",
            "%m/%d/%Y",
            "%m/%d/%y",
            "%m-%d-%Y",
            "%m-%d-%y",
            "%Y-%m-%dT%H:%M:%S",
            "%Y-%m-%dT%H:%M:%S.%f",
            "%Y-%m-%d %H:%M:%S",
            "%m/%d/%Y %H:%M",
            "%m/%d/%y %H:%M",
        ]


        for candidate in candidates:
            trimmed = candidate.strip()
            if not trimmed:
                continue
            try:
                dt = datetime.datetime.fromisoformat(trimmed.replace("Z", ""))
                return dt.date().isoformat()
            except ValueError:
                pass
            for fmt in formats:
                try:
                    dt = datetime.datetime.strptime(trimmed, fmt)
                    return dt.date().isoformat()
                except ValueError:
                    continue
        return None

    def add_date(value):
        normalized = normalize_date(value)
        if normalized:
            _add_unique_value(dates_processed, dates_seen, normalized)
        elif value:
            _add_unique_value(dates_processed, dates_seen, value)

    def add_alt_identifier(value):
        if value:
            _add_unique_value(alternate_identifiers, alternate_ids_seen, value)

    same_as = []

    def add_same_as(url):
        if url not in same_as:
            same_as.append(url)

    numeric_pattern = re.compile(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?")

    def _normalize_unit(value):
        if isinstance(value, dict):
            for key in ("label", "name", "id", "identifier"):
                candidate = value.get(key)
                if isinstance(candidate, str):
                    candidate = candidate.strip()
                if candidate:
                    return candidate
            return None
        if isinstance(value, str):
            text = value.strip()
            return text or None
        return value

    def _coerce_numeric(raw):
        if raw in (None, ""):
            return None
        if isinstance(raw, bool):
            return None
        if isinstance(raw, (int, float)):
            return int(raw) if isinstance(raw, int) or (isinstance(raw, float) and raw.is_integer()) else float(raw)
        if isinstance(raw, (list, tuple)) and raw:
            return _coerce_numeric(raw[0])
        text = str(raw).strip()
        if not text:
            return None
        cleaned = text.replace(",", "")
        match = numeric_pattern.search(cleaned)
        candidate = match.group(0) if match else cleaned
        try:
            decimal_value = Decimal(candidate)
        except InvalidOperation:
            return None
        if decimal_value == decimal_value.to_integral_value():
            return int(decimal_value)
        return float(decimal_value)

    def add_quantity(value, unit=None, label=None):
        if value in (None, "", [], {}, set()):
            return

        derived_unit = _normalize_unit(unit)
        derived_label = label.strip() if isinstance(label, str) else label
        raw_value = value

        if isinstance(value, dict):
            raw_value = value.get("value")
            if raw_value in (None, ""):
                raw_value = value.get("amount")
            if raw_value in (None, ""):
                raw_value = value.get("minValue")
            if raw_value in (None, ""):
                raw_value = value.get("maxValue")
            derived_unit = derived_unit or _normalize_unit(value.get("unitText") or value.get("unit") or value.get("unitLabel"))
            candidate_label = value.get("name") or value.get("label")
            if isinstance(candidate_label, str) and candidate_label.strip():
                derived_label = derived_label or candidate_label.strip()
        elif isinstance(value, (list, tuple)) and value:
            raw_value = value[0]

        numeric_value = _coerce_numeric(raw_value)
        if numeric_value is None:
            warning_key = (str(value), derived_label or label or "sampleQuantity")
            if warning_key not in quantity_warning_tracker:
                quantity_warning_tracker.add(warning_key)
                logger.warning(
                    "Skipping non-numeric sampleQuantity value %r for label %r",
                    value,
                    derived_label or label or "sampleQuantity",
                )
            return

        entry = {"@type": "QuantitativeValue", "value": numeric_value}
        if derived_unit:
            entry["unitText"] = derived_unit
        if derived_label:
            entry["name"] = derived_label
        _add_unique_dict(sample_quantities, quantity_seen, entry)

    def add_variable_measured(name=None, description=None):
        entry = {"@type": "DefinedTerm", "name": name, "description": description}
        _add_unique_dict(extra_variables, extra_variables_seen, entry)

    def add_variable_measured_value(name, raw_value):
        if raw_value in (None, "", [], {}, set()):
            return
        for value in _iter_string_values(raw_value):
            if value in (None, ""):
                continue
            add_variable_measured(name=name, description=str(value))

    def add_developmental_stage(name=None, min_value=None, max_value=None, unit_code=None, unit_text=None):
        entry = {
            "@type": "QuantitativeValue",
            "name": name,
            "minValue": min_value,
            "maxValue": max_value,
            "unitCode": unit_code,
            "unitText": unit_text,
        }
        _add_unique_dict(developmental_stages, developmental_seen, entry)

    def add_spatial_coverage(name=None):
        # Where the sample was collected. The NDE schema (2026-11-18) records this as
        # spatialCoverage with locationType "collection"; it dropped locationOfOrigin.
        if name in (None, ""):
            return
        _add_unique_dict(
            spatial_coverages,
            spatial_seen,
            {"@type": "AdministrativeArea", "name": name, "locationType": "collection"},
        )

    def add_associated_genotype(value):
        if value in (None, "", [], {}, set()):
            return
        for entry in _iter_string_values(value):
            if entry in (None, ""):
                continue
            _add_unique_value(associated_genotypes, associated_genotypes_seen, entry.strip() if isinstance(entry, str) else entry)

    def add_subject_sex(value):
        if value in (None, ""):
            return
        _add_unique_value(subject_sexes, subject_sexes_seen, value.strip() if isinstance(value, str) else value)

    if repertoire_id:
        add_alt_identifier(str(repertoire_id))

    for subject in subjects or []:
        if not isinstance(subject, dict):
            continue

        age = subject.get("age")
        age_min = subject.get("age_min")
        age_max = subject.get("age_max")
        age_unit = subject.get("age_unit")
        unit_code = None
        unit_text = None
        if isinstance(age_unit, dict):
            unit_code = age_unit.get("id")
            unit_text = age_unit.get("label")
        elif isinstance(age_unit, str):
            unit_text = age_unit.strip()
        if any(value not in (None, "") for value in (age, age_min, age_max, unit_code, unit_text)):
            add_developmental_stage(
                name=age,
                min_value=age_min,
                max_value=age_max,
                unit_code=unit_code,
                unit_text=unit_text,
            )

        add_subject_sex(subject.get("sex"))

        add_variable_measured_value("ethnicity", subject.get("ethnicity"))
        add_variable_measured_value("race", subject.get("race"))

        strain_name = subject.get("strain_name")
        if isinstance(strain_name, str) and strain_name.strip():
            add_associated_genotype(strain_name.strip())

        for species_block in _ensure_list(subject.get("species")):
            if isinstance(species_block, dict):
                add_species(species_block.get("id"), species_block.get("label"))
            elif isinstance(species_block, str):
                add_species(name=species_block.strip())

        # HLA typing: VDJServer's own subject.mhc list ("HLA-A*30:02"), or AIRR's genotype set.
        for allele in _ensure_list(subject.get("mhc")):
            if isinstance(allele, str):
                add_associated_genotype(allele)

        genotype = subject.get("genotype") or {}
        mhc_set = genotype.get("mhc_genotype_set")
        if isinstance(mhc_set, dict):
            add_associated_genotype(mhc_set.get("mhc_genotype_set_id"))
            for entry in _ensure_list(mhc_set.get("mhc_genotype_list")):
                if isinstance(entry, dict):
                    add_associated_genotype(entry.get("mhc_genotype_id"))
                    for allele in _ensure_list(entry.get("mhc_alleles")):
                        if isinstance(allele, dict) and isinstance(allele.get("allele_designation"), str):
                            add_associated_genotype(allele["allele_designation"])
            for entry in _ensure_list(mhc_set.get("mhc_genotype_class_list")):
                if isinstance(entry, dict):
                    add_associated_genotype(entry.get("mhc_genotype_id"))

        for diagnosis in _ensure_list(subject.get("diagnosis")):
            if not isinstance(diagnosis, dict):
                continue
            disease_block = diagnosis.get("disease_diagnosis") or {}
            if isinstance(disease_block, dict):
                name = disease_block.get("label") or disease_block.get("name")
                identifier = disease_block.get("id")
                if name or identifier:
                    add_health_condition(name or identifier, identifier)
            else:
                add_health_condition(str(disease_block), None)

            add_variable_measured_value("disease severity", diagnosis.get("disease_stage") or diagnosis.get("diseaseStage"))
            add_variable_measured_value("intervention", diagnosis.get("intervention"))
            add_variable_measured_value("prior therapies", diagnosis.get("prior_therapies") or diagnosis.get("priorTherapies"))

            immune_block = diagnosis.get("ImmuneCODE")
            if isinstance(immune_block, dict):
                collection_region = immune_block.get("collection_region")
                for region in _iter_string_values(collection_region):
                    if region in (None, ""):
                        continue
                    region_text = region.strip() if isinstance(region, str) else region
                    add_spatial_coverage(region_text)

    def _sample_fingerprint(entry):
        for candidate in ("sample_id", "sample_processing_id", "vdjserver_uuid", "identifier", "name"):
            value = entry.get(candidate)
            if value not in (None, ""):
                return f"id::{value}"
        try:
            return f"hash::{json.dumps(entry, sort_keys=True, default=str)}"
        except TypeError:
            return f"hash::{str(entry)}"

    def add_sample_object(entry):
        if not isinstance(entry, dict):
            return
        sample_copy = copy.deepcopy(entry)
        fingerprint = _sample_fingerprint(sample_copy)
        if fingerprint in sample_seen_keys:
            return
        sample_seen_keys.add(fingerprint)
        sample_objects.append(sample_copy)

    for sample in samples:
        add_sample_object(sample)

        for value in _ensure_list(sample.get("anatomic_site")):
            if isinstance(value, str):
                add_anatomical(name=value.strip())

        for tissue in _ensure_list(sample.get("tissue")):
            if isinstance(tissue, dict):
                add_anatomical(identifier=tissue.get("id"), name=(tissue.get("label") or tissue.get("value")))
            elif isinstance(tissue, str):
                add_anatomical(name=tissue.strip())

        for provider in _ensure_list(sample.get("biomaterial_provider")):
            if isinstance(provider, str):
                add_collector(provider.strip())

        for facility in _ensure_list(sample.get("sequencing_facility")):
            if isinstance(facility, str):
                add_collector(facility.strip())

        for method in _ensure_list(sample.get("cell_isolation")):
            if isinstance(method, str):
                add_collection_method(method.strip())

        for process in _ensure_list(sample.get("cell_processing_protocol")):
            if isinstance(process, str):
                add_sample_process(process.strip())

        for process in _ensure_list(sample.get("cell_storage")):
            if isinstance(process, str):
                add_sample_process(process.strip())

        for process in _ensure_list(sample.get("tissue_processing")):
            if isinstance(process, str):
                add_sample_process(process.strip())

        if sample.get("single_cell") not in (None, ""):
            add_sample_process(f"Single cell: {sample['single_cell']}")

        for linkage in _ensure_list(sample.get("physical_linkage")):
            # "none" says the chains are not physically linked; it is not a process.
            if isinstance(linkage, str) and linkage.strip().casefold() != "none":
                add_sample_process(linkage.strip())

        if isinstance(sample_id := sample.get("sample_id"), str) and (biosample := BIOSAMPLE.fullmatch(sample_id)):
            add_same_as(f"https://www.ncbi.nlm.nih.gov/biosample/{biosample.group(0)}")

        for state in _ensure_list(sample.get("cell_quality")):
            if isinstance(state, str):
                add_sample_state(state.strip())

        for state in _ensure_list(sample.get("template_quality")):
            if isinstance(state, str):
                add_sample_state(state.strip())

        for state in _ensure_list(sample.get("complete_sequences")):
            if isinstance(state, str):
                add_sample_state(state.strip())

        for stype in _ensure_list(sample.get("sample_type")):
            if isinstance(stype, str):
                add_sample_type(stype.strip())

        for template in _ensure_list(sample.get("template_class")):
            if isinstance(template, str):
                add_sample_type(template.strip())

        for phenotype in _ensure_list(sample.get("cell_phenotype")):
            if isinstance(phenotype, str):
                add_phenotype(phenotype.strip())

        for species in _ensure_list(sample.get("cell_species")):
            if isinstance(species, dict):
                add_species(species.get("id"), species.get("label"))
            elif isinstance(species, str):
                add_species(name=species.strip())

        for subset in _ensure_list(sample.get("cell_subset")):
            if isinstance(subset, dict):
                add_cell_type(subset.get("id"), subset.get("label"))
            elif isinstance(subset, str):
                add_cell_type(name=subset.strip())

        reference = sample.get("collection_time_point_reference")
        relative = sample.get("collection_time_point_relative")
        unit = sample.get("collection_time_point_relative_unit")
        duration = None
        if relative not in (None, ""):
            rel_str = str(relative).strip()
            unit_label = None
            if isinstance(unit, dict):
                unit_label = unit.get("label") or unit.get("id")
            elif isinstance(unit, str):
                unit_label = unit.strip()
            duration = f"{rel_str} {unit_label}".strip() if unit_label else rel_str
        if reference or duration:
            ref_value = reference.strip() if isinstance(reference, str) else reference
            add_temporal(ref_value, duration)

        for disease in _ensure_list(sample.get("disease_state_sample")):
            if isinstance(disease, str):
                add_health_condition(disease.strip())

        sequencing_files = sample.get("sequencing_files")
        for file_entry in _ensure_list(sequencing_files):
            if not isinstance(file_entry, dict):
                continue
            main_entry = {}
            # AIRR gives a file name, not a link; a URL, if a repository gives one, is kept as one.
            content_url = file_entry.get("file_url") or file_entry.get("content_url")
            if content_url:
                main_entry["contentUrl"] = content_url
            if file_entry.get("filename"):
                main_entry["name"] = file_entry["filename"]
            if file_entry.get("file_type"):
                main_entry["encodingFormat"] = file_entry["file_type"]
            if file_entry.get("sequencing_data_id"):
                data_id = str(file_entry["sequencing_data_id"])
                main_entry["identifier"] = data_id
                add_alt_identifier(data_id)
                if run := SEQUENCING_RUN.match(data_id):
                    add_same_as(f"https://www.ncbi.nlm.nih.gov/sra/{run.group(0)}")
            desc_parts = []
            if file_entry.get("read_direction"):
                desc_parts.append(f"direction: {file_entry['read_direction']}")
            if file_entry.get("read_length"):
                desc_parts.append(f"read_length: {file_entry['read_length']}")
            if file_entry.get("paired_read_length"):
                desc_parts.append(f"paired_read_length: {file_entry['paired_read_length']}")
            if file_entry.get("paired_read_direction"):
                desc_parts.append(f"paired_direction: {file_entry['paired_read_direction']}")
            if desc_parts:
                main_entry["description"] = "; ".join(desc_parts)
            add_distribution(main_entry)

            paired_filename = file_entry.get("paired_filename")
            if paired_filename:
                paired_entry = {"name": paired_filename}
                if file_entry.get("file_type"):
                    paired_entry["encodingFormat"] = file_entry["file_type"]
                if file_entry.get("sequencing_data_id"):
                    paired_entry["identifier"] = f"{file_entry['sequencing_data_id']}-paired"
                paired_desc = []
                if file_entry.get("paired_read_direction"):
                    paired_desc.append(f"direction: {file_entry['paired_read_direction']}")
                if file_entry.get("paired_read_length"):
                    paired_desc.append(f"read_length: {file_entry['paired_read_length']}")
                if paired_desc:
                    paired_entry["description"] = "; ".join(paired_desc)
                add_distribution(paired_entry)

        for kit in _ensure_list(sample.get("library_generation_kit_version")):
            if isinstance(kit, str):
                kit = kit.strip()

                if kit and not is_generic_version_string(kit):
                    add_measurement(name=kit)

        for method in _ensure_list(sample.get("library_generation_method")):
            if isinstance(method, str):
                add_measurement(name=method.strip())

        for protocol in _ensure_list(sample.get("library_generation_protocol")):
            if isinstance(protocol, str):
                add_measurement(description=protocol.strip())

        for pcr in _ensure_list(sample.get("pcr_target")):
            if isinstance(pcr, dict):
                locus = pcr.get("pcr_target_locus")
                desc_parts = []
                fwd = pcr.get("forward_pcr_primer_target_location")
                if fwd:
                    desc_parts.append(f"forward primer: {fwd}")
                rev = pcr.get("reverse_pcr_primer_target_location")
                if rev:
                    desc_parts.append(f"reverse primer: {rev}")
                description = "; ".join(desc_parts) if desc_parts else None
                add_variable_measured(name=locus, description=description)

        cell_number = sample.get("cell_number")
        if cell_number not in (None, ""):
            add_quantity(cell_number, label="cell_number")

        cells_per_reaction = sample.get("cells_per_reaction")
        if cells_per_reaction not in (None, ""):
            add_quantity(cells_per_reaction, label="cells_per_reaction")

        template_amount = sample.get("template_amount")
        template_unit = sample.get("template_amount_unit")
        if template_amount not in (None, ""):
            unit_label = None
            if isinstance(template_unit, dict):
                unit_label = template_unit.get("label") or template_unit.get("id")
            elif isinstance(template_unit, str):
                unit_label = template_unit.strip()
            add_quantity(template_amount, unit=unit_label, label="template_amount")

        for instrument in _ensure_list(sample.get("sequencing_platform")):
            if isinstance(instrument, str):
                add_instrument(instrument.strip())

        for instrument in _ensure_list(sample.get("sequencing_kit")):
            if isinstance(instrument, str):
                add_instrument(instrument.strip())

        run_date = sample.get("sequencing_run_date")
        if run_date:
            add_date(run_date)

        for alt in ("sequencing_run_id", "vdjserver_uuid", "sample_processing_id"):
            alt_value = sample.get(alt)
            if alt_value not in (None, ""):
                add_alt_identifier(str(alt_value))

        vdjserver_block = sample.get("vdjserver")
        if isinstance(vdjserver_block, dict):
            alt_value = vdjserver_block.get("vdjserver_uuid")
            if alt_value not in (None, ""):
                add_alt_identifier(str(alt_value))

    def _sample_sort_key(entry):
        if isinstance(entry, dict):
            for candidate in ("sample_id", "sample_processing_id", "vdjserver_uuid", "identifier", "name"):
                value = entry.get(candidate)
                if value not in (None, ""):
                    return str(value)
            try:
                return json.dumps(entry, sort_keys=True, default=str)
            except TypeError:
                return str(entry)
        return str(entry)

    sample_objects.sort(key=_sample_sort_key)
    if sample_objects:
        # Preserve the normalized raw samples temporarily so dataset.sample.itemListElement can
        # enumerate every underlying sample rather than just the aggregate Sample record.
        sample_record["sample"] = sample_objects

    # Note: "collectionSize" is a legacy artifact of the old SampleCollection model and is not
    # a valid property on schema.org Sample.

    if developmental_stages:
        normalized_stages = _normalize_quantitative_values(developmental_stages)
        sample_record["developmentalStage"] = (
            normalized_stages[0] if len(normalized_stages) == 1 else normalized_stages
        )
    if spatial_coverages:
        sample_record["spatialCoverage"] = spatial_coverages
    if subject_sexes:
        sample_record["sex"] = subject_sexes[0] if len(subject_sexes) == 1 else subject_sexes
    if associated_genotypes:
        sample_record["associatedGenotype"] = associated_genotypes

    if anatomical_structures:
        sample_record["anatomicalStructure"] = _normalize_defined_term_list(anatomical_structures)
    if collectors:
        sample_record["collector"] = [_infer_agent_type(copy.deepcopy(c)) for c in collectors if isinstance(c, dict)]
    if collection_methods:
        sample_record["collectionMethod"] = collection_methods
    if sample_processes:
        sample_record["sampleProcess"] = sample_processes
    if sample_states:
        sample_record["sampleState"] = sample_states
    if sample_types:
        # Keep the existing mapping but add missing @type; we'll revisit identifier mapping later.
        sample_record["sampleType"] = _normalize_defined_term_list(sample_types)
    if measurement_techniques:
        existing_measurements = sample_record.get("measurementTechnique", [])
        if isinstance(existing_measurements, dict):
            existing_measurements = [existing_measurements]
        elif not isinstance(existing_measurements, list):
            existing_measurements = []
        merged = []
        for item in existing_measurements:
            if isinstance(item, dict):
                merged.append(item)
        merged.extend([m for m in measurement_techniques if isinstance(m, dict)])

        normalized = _normalize_measurement_techniques(merged)
        if normalized:
            sample_record["measurementTechnique"] = normalized
    if phenotypes:
        sample_record["associatedPhenotype"] = phenotypes
    if species_entries:
        sample_record["species"] = _normalize_defined_term_list(species_entries)
    if cell_types:
        sample_record["cellType"] = _normalize_defined_term_list(cell_types)
    if temporal_coverages:
        sample_record["temporalCoverage"] = _normalize_temporal_coverage(temporal_coverages)
    if health_conditions:
        sample_record.setdefault("healthCondition", [])
        existing = {
            tuple(sorted((k, v) for k, v in entry.items()))
            for entry in sample_record["healthCondition"]
            if isinstance(entry, dict)
        }
        normalized_conditions = _normalize_defined_term_list(health_conditions)
        for entry in normalized_conditions:
            key = tuple(sorted((k, v) for k, v in entry.items()))
            if key not in existing:
                sample_record["healthCondition"].append(entry)
                existing.add(key)
    if distribution_entries:
        sample_record.setdefault("distribution", [])
        sample_record["distribution"].extend(_normalize_distribution(distribution_entries))
    if instruments:
        sample_record["instrument"] = instruments
    if dates_processed:
        sample_record["dateProcessed"] = dates_processed
    if alternate_identifiers:
        sample_record["alternateIdentifier"] = alternate_identifiers
    if same_as:
        sample_record["sameAs"] = same_as[0] if len(same_as) == 1 else same_as
    if sample_quantities:
        sample_record["sampleQuantity"] = _normalize_quantitative_values(sample_quantities)
    if extra_variables:
        existing_variables = sample_record.get("variableMeasured", [])
        if not isinstance(existing_variables, list):
            existing_variables = []
        existing_keys = {
            tuple(sorted((k, v) for k, v in entry.items()))
            for entry in existing_variables
            if isinstance(entry, dict)
        }
        for entry in extra_variables:
            key = tuple(sorted((k, v) for k, v in entry.items()))
            if key not in existing_keys:
                existing_variables.append(entry)
                existing_keys.add(key)
        sample_record["variableMeasured"] = existing_variables

    if sample_record.get("variableMeasured"):
        sample_record["variableMeasured"] = _normalize_variable_measured(sample_record["variableMeasured"])

    return sample_record


def build_sample_records(sid, metadata, dataset_record):
    dataset_identifier = dataset_record.get("identifier") or sid
    dataset_url = dataset_record.get("url")
    dataset_name = dataset_record.get("name") or sid

    all_subjects = metadata.get("subjects")
    if all_subjects is None:
        all_subjects = metadata.get("core", {}).get("subject") or []
    if isinstance(all_subjects, dict):
        all_subjects = [all_subjects]
    all_subjects = [s for s in all_subjects if isinstance(s, dict)]

    sample_groups = []
    repertoires = metadata.get("repertoires") or []
    if repertoires:
        for rep in repertoires:
            rep_samples = rep.get("sample") or []
            if isinstance(rep_samples, dict):
                rep_samples = [rep_samples]
            rep_samples = [s for s in rep_samples if isinstance(s, dict)]
            if not rep_samples:
                continue
            rep_subjects = [s for s in _ensure_list(rep.get("subject")) if isinstance(s, dict)]
            if not rep_subjects:
                rep_subjects = all_subjects
            sample_groups.append((rep_samples, rep.get("repertoire_id"), rep_subjects, rep))
    else:
        samples = metadata.get("samples")
        if samples is None:
            samples = metadata.get("core", {}).get("sample") or []
        if isinstance(samples, dict):
            samples = [samples]
        samples = [s for s in samples if isinstance(s, dict)]
        if samples:
            sample_groups.append((samples, None, all_subjects, None))

    records = []
    for samples, repertoire_id, subjects, repertoire in sample_groups:
        record = _build_sample_record(
            samples,
            dataset_record,
            dataset_identifier,
            dataset_url,
            dataset_name,
            repertoire_id=repertoire_id,
            subjects=subjects,
            repertoire=repertoire,
        )
        if record:
            records.append(record)

    return records
