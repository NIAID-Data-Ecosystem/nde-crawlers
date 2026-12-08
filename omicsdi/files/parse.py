import ast
import datetime
import logging
import re

from dateutil.parser import parse as date_parse

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s",
    level=logging.INFO,
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("nde-logger")

# Two parse defaults that differ in year, month and day: a part dateutil took from the default
# comes out different between the two parses.
DATE_DEFAULTS = (datetime.datetime(2000, 1, 1), datetime.datetime(2001, 2, 2))


def partial_date(value):
    """`value` as YYYY-MM-DD, YYYY-MM or YYYY, at the precision the source gave; None without a year."""
    try:
        first, second = (date_parse(value, ignoretz=True, default=d) for d in DATE_DEFAULTS)
    except (ValueError, OverflowError, TypeError):
        return None
    if first.year != second.year:
        return None
    if first.month != second.month:
        return f"{first.year:04d}"
    if first.day != second.day:
        return f"{first.year:04d}-{first.month:02d}"
    return first.date().isoformat()


# Strip trailing "(ncbitaxon:NNNN)" so we can use NNNN as the identifier and
# look up the canonical name. The match is case-insensitive — OmicsDI emits
# both "ncbitaxon" and "NCBItaxon" depending on the source.
_NCBITAXON_SUFFIX = re.compile(r"\s*\(\s*ncbitaxon\s*:\s*(\d+)\s*\)\s*$", re.IGNORECASE)


def _clean_species_name(value):
    """Return (clean_name, identifier_or_None).

    Handles two OmicsDI quirks:
    - "Homo Sapiens (ncbitaxon:9606)" -> ("Homo Sapiens", "9606")
    - "Homo sapiens" -> ("Homo sapiens", None)
    """
    if not isinstance(value, str):
        return value, None
    name = value.strip()
    m = _NCBITAXON_SUFFIX.search(name)
    if m:
        return name[: m.start()].strip(), m.group(1)
    return name, None


def _coerce_species_names(value):
    """Yield species name strings from OmicsDI's mixed shapes.

    The field arrives as a list, a string, or a string-ified list like
    "['Homo sapiens']" (also as a list item, e.g. NODE) depending on the upstream serializer. Normalize them
    all to a plain iterable of stripped strings.
    """
    if value is None:
        return
    if isinstance(value, list):
        for v in value:
            if v:
                yield from _coerce_species_names(v)
        return
    if isinstance(value, str):
        v = value.strip()
        if v.startswith("[") and v.endswith("]"):
            try:
                parsed = ast.literal_eval(v)
            except (ValueError, SyntaxError):
                parsed = None
            if isinstance(parsed, list):
                for p in parsed:
                    if p:
                        yield str(p).strip()
                return
        if v:
            yield v
        return
    yield str(value).strip()


def _variable_measured_entry(value):
    if value is None:
        return None
    name = str(value).strip()
    if not name or name.casefold() == "unknown":
        return None
    return {"@type": "DefinedTerm", "name": name}


# Placeholder values OmicsDI sends in keyword, tissue and disease lists.
_PLACEHOLDERS = frozenset(
    {"", "-", "n/a", "na", "none", "not applicable", "not available", "not provided", "not specified", "unknown"}
)

# cross_references keys holding PubMed ids, matched case-insensitively.
_PUBMED_KEYS = frozenset({"pubmed", "pubmed_id"})

# ProteomeXchange supplies `sample` for these domains' records, and OmicsDI wins the build merge.
_PROTEOMEXCHANGE_DOMAINS = frozenset({"pride", "jpost", "panorama"})

# A MetaboLights contact name may end in an initial or start with a title, e.g. "Jose M. Carazo".
_NAME_ABBREVIATION = re.compile(r"(?:^|\s)(?:[A-Z]{1,2}|Dr|Prof|Mr|Mrs|Ms)$")


def _is_placeholder(value):
    return not isinstance(value, str) or value.strip().casefold() in _PLACEHOLDERS


def _pmid(value):
    """A PubMed id without a trailing "/" (some records list "10023668/"); None unless digits."""
    value = str(value).strip().rstrip("/")
    return value if value.isdigit() else None


def _split_metabolights_contact(value):
    """Return (name, affiliation) from "Name. Affiliation. Address. e-mail phone."; drops address and e-mail."""
    parts = [part.strip() for part in str(value).split(". ")]
    name = parts.pop(0)
    while parts and _NAME_ABBREVIATION.search(name):
        name = f"{name}. {parts.pop(0)}"
    name = name.rstrip(".").strip()
    affiliation = parts[0].rstrip(".;").strip() if parts else ""
    if "@" in name:
        name = ""
    if "@" in affiliation:
        affiliation = ""
    return name, affiliation


def parse(record, dataset_name, _id, url):
    output = {
        "@context": "http://schema.org/",
        "@type": "Dataset",
        "url": url,
        "_id": _id,
        "identifier": _id,
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "Omics Discovery Index (OmicsDI)",
            "url": "https://www.omicsdi.org/",
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": url,
        },
        "distribution": {
            "@type": "DataDownload",
            "encodingFormat": "application/json",
            "contentUrl": f"https://www.omicsdi.org/ws/dataset/{dataset_name}/{_id}",
        },
    }

    keywords_set = set()
    authors = []
    mt = []
    vm = []
    species = []
    ia = []
    hc = []
    funding_list = []
    citations = []
    spatial_coverage = []
    is_related_to = []

    sd_publisher = {}
    if name := record.get("database"):
        sd_publisher["name"] = name
        sd_publisher["url"] = f"https://www.omicsdi.org/dataset/{dataset_name}/{_id}"
        sd_publisher["@type"] = "Organization"
        output["sdPublisher"] = sd_publisher

    if description := record.get("description"):
        output["description"] = description

    if name := record.get("name"):
        output["name"] = name

    if dataset_name == "ega":
        output["conditionsOfAccess"] = "Restricted"

    view_count = (record.get("scores") or {}).get("viewCount")
    if isinstance(view_count, int) and view_count > 0:
        output["interactionStatistic"] = {
            "@type": "InteractionCounter",
            "name": "OmicsDI views",
            "userInteractionCount": view_count,
            "interactionType": {"@type": "Action", "name": "View", "url": "https://schema.org/ViewAction"},
        }

    if dates := record.get("dates"):
        date_fields = {
            "publication": "datePublished",
            "submission": "dateCreated",
            "created": "dateCreated",
            "creation": "dateCreated",
            "last_modification": "dateModified",
            "last_modified": "dateModified",
            "modification": "dateModified",
            "updated": "dateModified",
            "release": "datePublished",
        }

        for key, output_field in date_fields.items():
            if date_value := dates.get(key):
                if parsed_date := partial_date(date_value):
                    output[output_field] = parsed_date
                else:
                    logger.error(f"Error parsing date for {key}: {date_value}")

    if additional := record.get("additional"):

        if isprivate := additional.get("isPrivate"):
            if isprivate == "true":
                return None

        # List of keys to check in `additional`
        keyword_keys = [
            "submitter_keywords",
            "curator_keywords",
            "instrument_platform",
            "modification",
            "software",
            "keywords",
            "metabolite_name",
            "PerturbationType_Level1",
            "PerturbationType_Level2",
            "PerturbationType_Level3",
            "keyword",
        ]

        # Iterate over the keys and update `keywords_set`
        for key in keyword_keys:
            if keywords := additional.get(key):
                keywords_set.update(keyword.strip() for keyword in keywords if not _is_placeholder(keyword))

        def parse_authors(author_names, affiliation=None, orcid=None):
            authors = []
            for i, author_name in enumerate(author_names):
                if _is_placeholder(author_name):
                    continue
                author = {"@type": "Person"}
                author["name"] = author_name
                affiliation_name = None
                if affiliation:
                    affiliation_name = affiliation[i] if len(affiliation) == len(author_names) else affiliation[0]
                if affiliation_name and affiliation_name.strip():
                    author["affiliation"] = {"@type": "Organization", "name": affiliation_name}
                if orcid:
                    author["identifier"] = (
                        f"https://orcid.org/{orcid[i]}"
                        if len(orcid) == len(author_names)
                        else f"https://orcid.org/{orcid[0]}"
                    )
                authors.append(author)
            return authors

        if author_names := additional.get("submitter"):
            orcid = None
            if record.get("cross_references") and record.get("cross_references").get("ORCID"):
                orcid = record.get("cross_references").get("ORCID")

            affiliation = additional.get("submitter_affiliation")
            authors.extend(parse_authors(author_names, affiliation, orcid))

        if author_names := additional.get("labhead"):
            affiliation = additional.get("labhead_affiliation")
            authors.extend(parse_authors(author_names, affiliation))

        if author_names := additional.get("contact_person"):
            authors.extend(parse_authors(author_names))

        if author_names := additional.get("corresponding_author_name"):
            authors.extend(parse_authors(author_names))

        if author_names := additional.get("first_author"):
            authors.extend(parse_authors(author_names))

        if not authors:
            if author_names := additional.get("author"):
                if dataset_name == "metabolights_dataset":
                    for contact in author_names:
                        name, affiliation = _split_metabolights_contact(contact)
                        authors.extend(parse_authors([name], [affiliation] if affiliation else None))
                else:
                    authors.extend(parse_authors(author_names))

        # List of keys to check in `additional`
        mt_keys = [
            "quantification_method",
            "technology_type",
            "dataset_type",
            "study_design",
            "study_type",
        ]

        # Iterate over the keys and append to `mt`, skipping the blank values
        # OmicsDI sends, e.g. quantification_method [""]
        for key in mt_keys:
            if mt_names := additional.get(key):
                for mt_name in mt_names:
                    mt_name = str(mt_name or "").strip()
                    if mt_name:
                        mt.append({"@type": "DefinedTerm", "name": mt_name})

        protocols = {
            "capillary_electrophoresis_protocol": {
                "url": "http://purl.obolibrary.org/obo/CHMO_0000702",
                "name": "capillary electrophoresis-mass spectrometry",
            },
            "chromatography_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000288",
                "name": "chromatography",
            },
            "hitology_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000496",
                "name": "histology",
            },
            "in_vivo_magnetic_resonance_assay_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000019",
                "name": "magnetic resonance imaging",
            },
            "in_vivo_magnetic_resonance_spectroscopy_protocol": {
                "url": "http://purl.obolibrary.org/obo/NCIT_C16810",
                "name": "Magnetic Resonance Spectroscopy",
            },
            "lipidomics_uplc_ms_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000721",
                "name": "ultra-performance liquid chromatography-mass spectrometry",
            },
            "magnetic_resonance_imaging_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000019",
                "name": "magnetic resonance imaging",
            },
            "mass_spectronomy_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000534",
                "name": "mass spectrometry",
            },
            "mass_spec_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000534",
                "name": "mass spectrometry",
            },
            "matrix_assisted_laser_desorption_ionization_protocol": {
                "url": "http://purl.obolibrary.org/obo/CHMO_0000054",
                "name": "matrix-assisted laser desorption-ionisation mass spectrometry",
            },
            "nmr_assay_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000709",
                "name": "nuclear magnetic resonance spectroscopy",
            },
            "nmr_spec_protocol": {
                "url": "http://purl.obolibrary.org/obo/MMO_0000709",
                "name": "nuclear magnetic resonance spectroscopy",
            },
        }

        # Iterate over the lookup dictionary
        for key, value in protocols.items():
            if additional.get(key):  # Check if the key exists in `additional`
                mt.append({"@type": "DefinedTerm", **value})

        # Define a lookup dictionary for prefixes
        imaging_protocols = {
            "3d_desi_imaging": {
                "url": "http://purl.obolibrary.org/obo/CHMO_0000484",
                "name": "desorption electrospray ionisation mass spectrometry",
            },
            "3d_maldi_imaging": {
                "url": "http://purl.obolibrary.org/obo/CHMO_0000054",
                "name": "matrix-assisted laser desorption-ionisation imaging mass spectrometry",
            },
        }

        # Iterate over the lookup dictionary
        for prefix, value in imaging_protocols.items():
            if any(key.startswith(prefix) and additional.get(key) for key in additional.keys()):
                mt.append({"@type": "DefinedTerm", **value})
                break

        if sameAs := additional.get("full_dataset_link"):
            output["sameAs"] = sameAs

        if vm_names := additional.get("omics_type"):
            for vm_name in vm_names:
                if vm_entry := _variable_measured_entry(vm_name):
                    vm.append(vm_entry)

        if vm_names := additional.get("study_factor"):
            for vm_name in vm_names:
                if vm_entry := _variable_measured_entry(vm_name):
                    vm.append(vm_entry)

        for key in ["species", "Organism", "taxonomy"]:
            if species_names := additional.get(key):
                for species_name in _coerce_species_names(species_names):
                    name, identifier = _clean_species_name(species_name)
                    if not name:
                        continue
                    entry = {"@type": "DefinedTerm", "name": name}
                    if identifier:
                        entry["identifier"] = identifier
                    species.append(entry)

        if additional.get("GenotypeID") and not additional.get("Organism"):
            for infectious_agent in _coerce_species_names(additional.get("GenotypeID")):
                name, identifier = _clean_species_name(infectious_agent)
                if not name:
                    continue
                entry = {"@type": "DefinedTerm", "name": name}
                if identifier:
                    entry["identifier"] = identifier
                ia.append(entry)
        elif species_names := additional.get("GenotypeID"):
            for species_name in _coerce_species_names(species_names):
                name, identifier = _clean_species_name(species_name)
                if not name:
                    continue
                entry = {"@type": "DefinedTerm", "name": name}
                if identifier:
                    entry["identifier"] = identifier
                species.append(entry)

        if (
            additional.get("GenotypeID_Systematic")
            and not additional.get("Organism")
            and not additional.get("GenotypeID")
        ):
            for infectious_agent in _coerce_species_names(additional.get("GenotypeID_Systematic")):
                name, identifier = _clean_species_name(infectious_agent)
                if not name:
                    continue
                entry = {"@type": "DefinedTerm", "name": name}
                if identifier:
                    entry["identifier"] = identifier
                ia.append(entry)
        elif species_names := additional.get("GenotypeID_Systematic"):
            for species_name in _coerce_species_names(species_names):
                name, identifier = _clean_species_name(species_name)
                if not name:
                    continue
                entry = {"@type": "DefinedTerm", "name": name}
                if identifier:
                    entry["identifier"] = identifier
                species.append(entry)

        for key in ["condition", "disease"]:
            if hc_names := additional.get(key):
                for hc_name in hc_names:
                    # "normal" marks Expression Atlas control groups.
                    if not _is_placeholder(hc_name) and hc_name.strip().casefold() != "normal":
                        hc.append({"@type": "DefinedTerm", "name": hc_name})

        if dataset_name not in _PROTEOMEXCHANGE_DOMAINS:
            tissues = {}
            for tissue in _coerce_species_names(additional.get("tissue")):
                if not _is_placeholder(tissue):
                    tissues.setdefault(tissue.casefold(), tissue)
            if tissues:
                output["sample"] = {
                    "@type": "SampleCollection",
                    "aggregateElement": {
                        "@type": "Sample",
                        "anatomicalStructure": [{"@type": "DefinedTerm", "name": label} for label in tissues.values()],
                    },
                }

        if description := additional.get("description"):
            if output.get("description"):
                output["description"] += description[0]
            else:
                output["description"] = description[0]

        if legend := additional.get("legend"):
            if not output.get("description"):
                output["description"] = legend[0]

        if doi := additional.get("doi"):
            output["doi"] = doi

        funder_names = additional.get("funding") or []
        grant_ids = additional.get("funding_grant_id") or []
        if len(funder_names) == 1 and len(grant_ids) == 1:
            grants = [(funder_names[0], grant_ids[0])]
        else:
            # The two lists are not in the same order, e.g. S-SCDT-EMBOJ-2021-108397.
            grants = [(funder_name, None) for funder_name in funder_names]
            grants += [(None, grant_id) for grant_id in grant_ids]
        for funder_name, grant_id in grants:
            funding = {"@type": "MonetaryGrant"}
            if funder_name:
                funding["funder"] = {"@type": "Organization", "name": funder_name}
            if grant_id:
                funding["identifier"] = grant_id
            if len(funding) > 1:
                funding_list.append(funding)

        if locations := additional.get("location"):
            for location in locations:
                spatial_coverage.append({"@type": "AdministrativeArea", "name": location})

        if dois := additional.get("publication_doi"):
            for doi in dois:
                citation = {"@type": "ScholarlyArticle", "doi": doi}
                citations.append(citation)
        for value in [*(additional.get("publication_pubmed") or []), *(additional.get("pubmed") or [])]:
            if pmid := _pmid(value):
                citations.append({"@type": "ScholarlyArticle", "pmid": pmid})

        if start_year := additional.get("study_start_year"):
            if start_date := partial_date(start_year[0]):
                output["temporalCoverage"] = {"@type": "TemporalInterval", "startDate": start_date}
            else:
                logger.error(f"Error parsing date for study_start_year: {start_year[0]}")

    if cross_references := record.get("cross_references"):
        xref_pmids = []
        xref_dois = []
        taxon_ids = {term.get("identifier") for term in species + ia}
        for key, values in cross_references.items():
            key = key.casefold()
            for value in values if isinstance(values, list) else [values]:
                value = str(value).strip()
                if key in _PUBMED_KEYS:
                    # NODE also lists DOIs here.
                    if pmid := _pmid(value):
                        xref_pmids.append(pmid)
                    elif value.startswith("10."):
                        xref_dois.append(value)
                elif key == "doi" and value.startswith("10."):
                    xref_dois.append(value)
                elif key == "taxonomy" and value.isdigit() and value not in taxon_ids:
                    taxon_ids.add(value)
                    species.append({"@type": "DefinedTerm", "identifier": value})

        if xref_pmids:
            output["pmids"] = ",".join(dict.fromkeys(xref_pmids))

        citation_dois = {str(work.get("doi")).casefold() for work in citations if work.get("doi")}
        for xref_doi in dict.fromkeys(xref_dois):
            # The record's own DOI ends in its accession, e.g. 10.6019/EMPIAR-10514.
            if xref_doi.casefold().endswith(f"/{_id}".casefold()):
                output.setdefault("doi", xref_doi)
            elif xref_doi.casefold() not in citation_dois:
                citation_dois.add(xref_doi.casefold())
                citations.append({"@type": "ScholarlyArticle", "doi": xref_doi})

        is_related_to_keys = [
            "Chinese Clinical Trial Register",
            "Chinese Medicine Clinical Trials Registry",
            "cl",
            "Clinical Research Information Service",
            "Clinical Trials Registry - India",
            "ClinicalTrials___gov",
            "Deutschen Register Klinischer Studien",
            "EU Clinical Trials Register",
            "International Clinical Trials Registry Platform",
            "Iranian Registry of Clinical Trials",
            "Primary Registries Network",
            "Japan Registry of Clinical Trials",
            "nct",
            "Netherlands National Trial Register",
            "Registro Brasileiro de Ensaios Clínicos",
            "Thai Clinical Trials Register",
        ]

        # Iterate over the keys and append identifiers
        for key in is_related_to_keys:
            if identifiers := cross_references.get(key):
                for identifier in identifiers:
                    is_related_to.append({"@type": "CreativeWork", "identifier": identifier})

        # Define a lookup dictionary for cross_references
        is_related_to_lookup = {
            "arrayexpress": "https://www.omicsdi.org/dataset/biostudies-arrayexpress/{}",
            "biomodels__db": "https://www.omicsdi.org/dataset/biomodels/{}",
            "bioproject": "https://www.omicsdi.org/dataset/project/{}",
            "massive": "https://www.omicsdi.org/dataset/massive/{}",
            "Massive": "https://www.omicsdi.org/dataset/massive/{}",
            "Pride": "https://www.omicsdi.org/dataset/pride/{}",
            "PrideTest": "https://www.omicsdi.org/dataset/pride/{}",
            "PrideArchive": "https://www.omicsdi.org/dataset/pride/{}",
            "PeptideAtlas": "https://www.omicsdi.org/dataset/peptide_atlas/{}",
            "Metabolights": "https://www.omicsdi.org/dataset/metabolights_dataset/{}",
            "EGA": "https://www.omicsdi.org/dataset/ega/{}",
            "NODE": "https://www.omicsdi.org/dataset/node/{}",
        }

        # Iterate over the lookup dictionary
        for key, url_template in is_related_to_lookup.items():
            if identifiers := cross_references.get(key):
                for identifier in identifiers:
                    is_related_to.append(
                        {
                            "@type": "CreativeWork",
                            "identifier": identifier,
                            "url": url_template.format(identifier),
                        }
                    )

        # if hc_names := cross_references.get("hp"):
        #     for hc_name in hc_names:
        #         if hc_name:
        #             hc.append({"identifier": hc_name})

    # add lists to output
    if keywords_set:
        keywords_list = list(keywords_set)
        if len(keywords_list) > 1:
            output["keywords"] = keywords_list
        else:
            output["keywords"] = keywords_list[0]

    # Map variables to their corresponding output keys
    output_mappings = {
        "author": authors,
        "measurementTechnique": mt,
        "variableMeasured": vm,
        "species": species,
        "infectiousAgent": ia,
        "healthCondition": hc,
        "funding": funding_list,
        "citation": citations,
        "spatialCoverage": spatial_coverage,
        "isRelatedTo": is_related_to,
    }

    # Iterate over the mappings and add non-empty values to the output
    for output_key, value in output_mappings.items():
        if value:  # Check if the value is not empty
            output[output_key] = value

    return output
