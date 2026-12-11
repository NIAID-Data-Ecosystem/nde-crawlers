import datetime
import logging
import math
import re

import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

PROJECT_UUID_RE = re.compile(r"(?<![0-9a-fA-F])([0-9a-fA-F]{32})(?![0-9a-fA-F])")
# e.g. "Illumina NovaSeq 6000 (EFO:0008637)"
INSTRUMENT_EFO_RE = re.compile(r"([^(),]+) \((EFO:\d+)\)")
SAMPLE_ENTITY_TYPES = {"specimens": "specimen", "cellLines": "cell line", "organoids": "organoid"}


def format_uuid(value):
    return f"{value[:8]}-{value[8:12]}-{value[12:16]}-{value[16:20]}-{value[20:]}"


def format_size(size_bytes):
    """A byte count as text with a decimal unit, e.g. 1754012023 -> "1.75 GB"; None unless a positive number."""
    try:
        size = float(size_bytes)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(size) or size <= 0:
        return None
    for unit in ("bytes", "KB", "MB", "GB", "TB", "PB"):
        if size < 1000 or unit == "PB":
            break
        size /= 1000
    if unit == "bytes":
        return f"{int(size)} bytes"
    return f"{size:.2f}".rstrip("0").rstrip(".") + f" {unit}"


def get_project_uuid(source):
    """Extract a project UUID from an Azul catalog source."""
    if isinstance(source, dict):
        source = source.get("sourceSpec")

    if not isinstance(source, str):
        raise ValueError(f"Unexpected HCA source format: {source}")

    match = PROJECT_UUID_RE.search(source)
    if not match:
        raise ValueError(f"No project UUID found in HCA source: {source}")

    return format_uuid(match.group(1).lower())


def retrieve_ids():
    """Get all project IDs from the HCA and convert to UUID format"""
    url = "https://service.azul.data.humancellatlas.org/index/catalogs"

    sources = requests.get(url).json()["catalogs"]
    for key in sources:
        sources = sources[key]["plugins"]["repository"]["sources"]
        break

    logger.info("Retrieving %s project IDs", len(sources))

    uuids = []
    for source in sources:
        uuids.append(get_project_uuid(source))
    return uuids


def retrieve_project_metadata():
    """Get project metadata from UUIDS"""
    uuids = retrieve_ids()
    logger.info("Retrieving individual project metadata")
    count = 0
    meta = []
    for uuid in uuids:
        count += 1
        logger.info(f"Retrieving project {count} of {len(uuids)}")
        url = f"https://service.azul.data.humancellatlas.org/index/projects/{uuid}"
        r = requests.get(url)
        meta.append(r.json())
    return meta


def get_same_as(accession):
    """Get the url for a given accession"""
    if accession.startswith(("SRP", "ERP", "DRP", "SRR", "SRX")):
        return f"https://www.ebi.ac.uk/ena/browser/view/{accession}"
    elif accession.startswith(("GSE", "GSM", "GDS")):
        return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={accession}"
    elif accession.startswith(("E-GEOD-")):
        # GEO imports were removed from ArrayExpress/BioStudies; their pages no longer exist
        return None
    elif accession.startswith(("E-")):
        return f"https://www.ebi.ac.uk/arrayexpress/experiments/{accession}"
    elif accession.startswith(("PRJEB")):
        return f"https://www.ebi.ac.uk/ena/browser/view/{accession}"
    elif accession.startswith(("PRJ")):
        return f"https://www.ncbi.nlm.nih.gov/bioproject/{accession}"
    elif accession.startswith(("EGAD")):
        return f"https://ega-archive.org/datasets/{accession}"
    elif accession.startswith(("EGA")):
        return f"https://ega-archive.org/studies/{accession}"
    elif accession.startswith(("S-")):
        return f"https://www.ebi.ac.uk/biostudies/dsp/studies/{accession}"
    elif accession.startswith(("phs")):
        return f"https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id={accession}"
    else:
        logger.info(f"No sameAs found for {accession}")
        return None


def parse():
    count = 0
    project_meta = retrieve_project_metadata()
    for metadata in project_meta:
        count += 1
        logger.info(f"Parsing project {count} of {len(project_meta)}")
        output = {
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Human Cell Atlas (HCA)",
                "url": "https://data.humancellatlas.org/",
                "versionDate": datetime.date.today().isoformat(),
            },
            "@type": "Dataset",
        }
        if entry_id := metadata.get("entryId"):
            url = f"https://data.humancellatlas.org/explore/projects/{entry_id}"
            output["url"] = url
            output["includedInDataCatalog"]["archivedAt"] = url
            output["_id"] = f"HCA_{entry_id}"
        else:
            logger.error("No entryId found for project. Skipping...")
            continue

        if projects := metadata.get("projects"):
            aggregate_element = {"@type": "Sample"}
            for project in projects:
                if project_title := project.get("projectTitle"):
                    output["name"] = project_title

                if cell_count := project.get("estimatedCellCount"):
                    aggregate_element["sampleQuantity"] = [
                        {"@type": "QuantitativeValue", "value": cell_count, "unitText": "cells"}
                    ]

                if project_description := project.get("projectDescription"):
                    output["description"] = project_description

                if contributors := project.get("contributors"):
                    authors = []
                    for contributor in contributors:
                        author_dict = {"@type": "Person"}
                        if institution := contributor.get("institution"):
                            author_dict["affiliation"] = {"@type": "Organization", "name": institution}
                        if name := contributor.get("contactName"):
                            # "given,middle,family" when it has commas; a free-form name otherwise
                            if "," in name:
                                name_parts = [part.strip() for part in name.split(",")]
                                if name_parts[0]:
                                    author_dict["givenName"] = name_parts[0]
                                if name_parts[-1]:
                                    author_dict["familyName"] = name_parts[-1]
                                author_dict["name"] = " ".join(part for part in name_parts if part)
                            else:
                                author_dict["name"] = name.strip()
                        if role := contributor.get("projectRole"):
                            author_dict["role"] = role
                        if laboratory := contributor.get("laboratory"):
                            if "affiliation" in author_dict:
                                author_dict["affiliation"]["name"] += ", " + laboratory
                            else:
                                author_dict["affiliation"] = {"@type": "Organization", "name": laboratory}
                        if author_dict:
                            authors.append(author_dict)
                    if len(authors):
                        output["author"] = authors

                if publications := project.get("publications"):
                    citations = []
                    for publication in publications:
                        citation_dict = {"@type": "ScholarlyArticle"}
                        if title := publication.get("publicationTitle"):
                            citation_dict["name"] = title
                        if url := publication.get("publicationUrl"):
                            citation_dict["url"] = url
                        if doi := publication.get("doi"):
                            citation_dict["doi"] = doi
                        if citation_dict:
                            citations.append(citation_dict)
                    if len(citations):
                        output["citation"] = citations

                if links := project.get("supplementaryLinks"):
                    other_links = []
                    github_links = []
                    for link in links:
                        if link is not None:
                            if "github" in link:
                                github_links.append(link)
                            else:
                                other_links.append(link)
                    if len(other_links):
                        output["mainEntityOfPage"] = other_links
                    if len(github_links):
                        is_based_on = []
                        for link in github_links:
                            is_based_on.append({"@type": "ComputationalTool", "codeRepository": link})
                        output["isBasedOn"] = is_based_on

                # skip labels generated from the title (spaces removed, cut at 50 characters)
                project_shortname = project.get("projectShortname")
                squashed_title = "".join((project.get("projectTitle") or "").split())
                if project_shortname and not squashed_title.startswith(project_shortname):
                    output["alternateName"] = project_shortname

                if accessions := project.get("accessions"):
                    identifiers = []
                    same_as_list = []
                    for accession_dict in accessions:
                        if accession := accession_dict.get("accession"):
                            identifiers.append(accession)
                            same_as = get_same_as(accession)
                            if same_as is not None:
                                same_as_list.append(same_as)
                    if len(identifiers):
                        output["identifier"] = identifiers
                    if len(same_as_list):
                        output["sameAs"] = same_as_list

                if accessible := project.get("accessible"):
                    output["isAccessibleForFree"] = accessible
                # accessible is false for managed-access projects (DUOS approval)
                if accessible is not None:
                    output["conditionsOfAccess"] = "Open" if accessible else "Restricted"

                usage_info = {"@type": "CreativeWork"}
                if data_use_restriction := project.get("dataUseRestriction"):
                    usage_info["name"] = data_use_restriction
                if duos_id := project.get("duosId"):
                    usage_info["url"] = f"https://duos.org/dataset/{duos_id}"
                if len(usage_info) > 1:
                    output["usageInfo"] = usage_info

                is_part_of = []
                for tissue_atlas in project.get("tissueAtlas") or []:
                    if isinstance(tissue_atlas, dict) and tissue_atlas.get("atlas"):
                        name = f"{tissue_atlas['atlas']} {tissue_atlas.get('version') or ''}".strip()
                        is_part_of.append({"@type": "CreativeWork", "name": f"{name} Tissue Atlas"})
                for network in project.get("bionetworkName") or []:
                    if network is not None:
                        is_part_of.append({"@type": "CreativeWork", "name": f"{network} Biological Network Collection"})
                if len(is_part_of):
                    output["isPartOf"] = is_part_of

            sample_types = []
            if samples := metadata.get("samples"):
                keywords = []
                for sample in samples:
                    for entity_type in sample.get("sampleEntityType") or []:
                        sample_types.append(SAMPLE_ENTITY_TYPES.get(entity_type, entity_type))
                    if eff_organs := sample.get("effectiveOrgan"):
                        for eff_organ in eff_organs:
                            if eff_organ is not None:
                                keywords.append(eff_organ)
                    if organs := sample.get("organ"):
                        for organ in organs:
                            if organ is not None:
                                keywords.append(organ)
                    if organ_parts := sample.get("organPart"):
                        for organ_part in organ_parts:
                            if organ_part is not None:
                                keywords.append(organ_part)
                    if diseases := sample.get("disease"):
                        health_conditions = []
                        for disease in diseases:
                            if disease == "normal":
                                health_conditions.append({"@type": "DefinedTerm", "name": "healthy"})
                            elif disease is not None:
                                health_conditions.append({"@type": "DefinedTerm", "name": disease})
                        if len(health_conditions):
                            output["healthCondition"] = health_conditions
                if len(keywords):
                    output["keywords"] = list(set(keywords))

            # collection sites only; effectiveOrgan of an organoid or cell line is the organ it models
            anatomical_structures = []
            for specimen in metadata.get("specimens") or []:
                for organ in (specimen.get("organ") or []) + (specimen.get("organPart") or []):
                    if organ is not None and organ not in anatomical_structures:
                        anatomical_structures.append(organ)
            if len(anatomical_structures):
                aggregate_element["anatomicalStructure"] = [
                    {"@type": "DefinedTerm", "name": organ} for organ in anatomical_structures
                ]

            if donor_organisms := metadata.get("donorOrganisms"):
                species_list = []
                sexes = []
                stages = []
                donor_count = 0
                # donor diseases other than the specimen diseases in healthCondition
                health_condition_names = [term["name"] for term in output.get("healthCondition", [])]
                phenotypes = []
                for donor_organism in donor_organisms:
                    donor_count += donor_organism.get("donorCount") or 0
                    for disease in donor_organism.get("disease") or []:
                        if disease not in (None, "normal", *health_condition_names, *phenotypes):
                            phenotypes.append(disease)
                    for single_species in donor_organism.get("genusSpecies") or []:
                        term = {"@type": "DefinedTerm", "name": single_species}
                        if single_species is not None and term not in species_list:
                            species_list.append(term)
                    for sex in donor_organism.get("biologicalSex") or []:
                        if sex not in (None, "unknown") and sex not in sexes:
                            sexes.append(sex)
                    for stage in donor_organism.get("developmentStage") or []:
                        if stage is not None and stage not in stages:
                            stages.append(stage)
                if len(species_list):
                    output["species"] = species_list
                if len(sexes):
                    aggregate_element["sex"] = sexes
                if len(stages):
                    aggregate_element["developmentalStage"] = [
                        {"@type": "DefinedTerm", "name": stage} for stage in stages
                    ]
                if donor_count:
                    aggregate_element.setdefault("sampleQuantity", []).append(
                        {"@type": "QuantitativeValue", "value": donor_count, "unitText": "donors"}
                    )
                if len(phenotypes):
                    aggregate_element["associatedPhenotype"] = [
                        {"@type": "DefinedTerm", "name": phenotype} for phenotype in phenotypes
                    ]

            cell_types = []
            for cell_suspension in metadata.get("cellSuspensions") or []:
                for cell_type in cell_suspension.get("selectedCellType") or []:
                    if cell_type is not None and cell_type not in cell_types:
                        cell_types.append(cell_type)
            if len(cell_types):
                aggregate_element["cellType"] = [
                    {"@type": "DefinedTerm", "name": cell_type} for cell_type in cell_types
                ]

            techniques = []
            instruments = []
            for protocol in metadata.get("protocols") or []:
                for technique in protocol.get("libraryConstructionApproach") or []:
                    if technique is not None and technique not in techniques:
                        techniques.append(technique)
                for instrument in protocol.get("instrumentManufacturerModel") or []:
                    if instrument is None:
                        continue
                    term = {"@type": "DefinedTerm", "name": instrument}
                    if match := INSTRUMENT_EFO_RE.fullmatch(instrument):
                        term = {"@type": "DefinedTerm", "name": match.group(1), "identifier": match.group(2)}
                    if term not in instruments:
                        instruments.append(term)
                for nucleic_acid_source in protocol.get("nucleicAcidSource") or []:
                    if nucleic_acid_source is not None and nucleic_acid_source not in sample_types:
                        sample_types.append(nucleic_acid_source)
            if len(techniques):
                output["measurementTechnique"] = [
                    {"@type": "DefinedTerm", "name": technique} for technique in techniques
                ]
            if len(instruments):
                aggregate_element["instrument"] = instruments
            if len(sample_types):
                aggregate_element["sampleType"] = [
                    {"@type": "DefinedTerm", "name": sample_type} for sample_type in sample_types
                ]

            if len(aggregate_element) > 1:
                output["sample"] = {"@type": "SampleCollection", "aggregateElement": aggregate_element}

            # one DataDownload per file format summary; totalSize is the format's total in bytes
            distribution = []
            for file_type_summary in metadata.get("fileTypeSummaries") or []:
                data_download = {"@type": "DataDownload"}
                if file_format := file_type_summary.get("format"):
                    data_download["encodingFormat"] = file_format.lstrip(".")
                if content_size := format_size(file_type_summary.get("totalSize")):
                    data_download["contentSize"] = content_size
                if content_descriptions := [d for d in file_type_summary.get("contentDescription") or [] if d]:
                    data_download["description"] = ", ".join(content_descriptions)
                if len(data_download) > 1:
                    distribution.append(data_download)
            if len(distribution):
                output["distribution"] = distribution

            if dates := metadata.get("dates"):
                for date in dates:
                    if last_modified := date.get("lastModifiedDate"):
                        output["dateModified"] = datetime.datetime.strptime(
                            last_modified, "%Y-%m-%dT%H:%M:%S.%f%z"
                        ).strftime("%Y-%m-%d")
                    if submission_date := date.get("submissionDate"):
                        output["datePublished"] = datetime.datetime.strptime(
                            submission_date, "%Y-%m-%dT%H:%M:%S.%f%z"
                        ).strftime("%Y-%m-%d")

            if not output.get("species"):
                output["species"] = {"@type": "DefinedTerm", "name": "homo sapiens"}

        yield output
