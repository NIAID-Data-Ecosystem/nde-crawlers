import datetime
import json
import os
import re
import traceback
from pathlib import Path

import dateutil.parser

from .sample_charateristics import insert_value, parse_sample_characteristics, parse_series_sample_characteristics

try:
    from config import logger
except ImportError:
    import logging

    logger = logging.getLogger(__name__)


def get_full_name(name):
    parts = name.split(",")
    while len(parts) < 3:
        parts.append("")
    if len(parts) > 3:
        parts = [parts[0], "".join(parts[1:-1]), parts[-1]]
    first, middle, last = parts
    full_name = " ".join([part.strip() for part in [first, middle, last] if part.strip()])
    return full_name


def build_species(names, taxids):
    """DefinedTerms for GEO organism names, carrying the NCBI taxid listed alongside them."""
    if not names:
        return []
    names = names if isinstance(names, list) else [names]
    taxids = taxids if isinstance(taxids, list) else ([] if taxids is None else [taxids])

    species = []
    for i, name in enumerate(names):
        term = {"@type": "DefinedTerm", "name": name}
        if i < len(taxids) and str(taxids[i]).strip().isdigit():
            term["identifier"] = str(taxids[i]).strip()
        if term not in species:
            species.append(term)
    return species


_BIOPROJECT_ACCESSION = re.compile(r"\bPRJ[A-Z]{2}\d+\b")
PUBMED_URL = re.compile(r"https?://(?:www\.)?(?:pubmed\.ncbi\.nlm\.nih\.gov|ncbi\.nlm\.nih\.gov/pubmed)/(\d+)")
DOI_URL = re.compile(r"https?://(?:dx\.)?doi\.org/(10\.\S+)", re.IGNORECASE)


def build_bioprojects(relations, series_title=None, gp_ids=None):
    """isBasedOn entries for the BioProjects a series lists in !Series_relation.

    "BioProject: https://www.ncbi.nlm.nih.gov/bioproject/PRJNA254351"; some
    series give the bare accession in !Series_gp_id instead. The
    entries match the NCBI SRA crawler's, so a project's GEO series, SRA study
    and BioProject records all name it the same way. A series lists the
    BioProject GEO registered for it, which carries the series title; umbrella
    projects such as ENCODE's aren't listed there.
    """
    relations = relations if isinstance(relations, list) else [relations] if relations else []
    gp_ids = gp_ids if isinstance(gp_ids, list) else [gp_ids] if gp_ids else []
    relations = relations + [f"BioProject: {gp_id}" for gp_id in gp_ids]

    bioprojects = []
    for relation in relations:
        if not relation.startswith("BioProject:"):
            continue
        if match := _BIOPROJECT_ACCESSION.search(relation):
            entry = {
                "@type": "CreativeWork",
                "identifier": match.group(),
                "url": f"https://www.ncbi.nlm.nih.gov/bioproject/{match.group()}",
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "NCBI BioProject",
                    "url": "https://www.ncbi.nlm.nih.gov/bioproject/",
                },
            }
            if series_title:
                entry["name"] = series_title
            if entry not in bioprojects:
                bioprojects.append(entry)
    return bioprojects


# !Sample_type values that name a technique: "SRA" marks a sequencing submission.
TECHNIQUE_SAMPLE_TYPES = frozenset({"SRA", "SAGE", "MPSS", "SARST"})


def sample_type_names(sample_type):
    """!Sample_type values that name a sample type."""
    names = sample_type if isinstance(sample_type, list) else [sample_type] if sample_type else []
    return [name for name in names if name not in TECHNIQUE_SAMPLE_TYPES]


# !Sample_relation labels followed by the sample's URL in that NCBI database.
SAME_AS_RELATIONS = ("BioSample: ", "SRA: ")

FILE_URL_SCHEMES = ("ftp://", "http://", "https://")

# EDAM formats by EDAM's file-extension annotation or label, for the extensions GEO supplementary files use.
EDAM_FORMATS = {
    "bed": "http://edamontology.org/format_3003",
    "bedgraph": "http://edamontology.org/format_3583",
    "bigwig": "http://edamontology.org/format_3006",
    "bw": "http://edamontology.org/format_3006",
    "cel": "http://edamontology.org/format_1638",
    "chp": "http://edamontology.org/format_1644",
    "csv": "http://edamontology.org/format_3752",
    "gpr": "http://edamontology.org/format_3829",
    "h5": "http://edamontology.org/format_3590",
    "hdf5": "http://edamontology.org/format_3590",
    "idat": "http://edamontology.org/format_3578",
    "json": "http://edamontology.org/format_3464",
    "loom": "http://edamontology.org/format_3913",
    "mtx": "http://edamontology.org/format_3916",
    "r": "http://edamontology.org/format_3999",
    "tab": "http://edamontology.org/format_3475",
    "tar": "http://edamontology.org/format_3981",
    "tsv": "http://edamontology.org/format_3475",
    "txt": "http://edamontology.org/format_2330",
    "xls": "http://edamontology.org/format_3468",
    "xlsx": "http://edamontology.org/format_3620",
    "xml": "http://edamontology.org/format_2332",
    "zip": "http://edamontology.org/format_3987",
}
GZIP_FORMAT = "http://edamontology.org/format_3989"


def file_download(url):
    """DataDownload for a supplementary file, with EDAM formats read from its file name."""
    name = url.rsplit("/", 1)[-1].lower()
    formats = []
    if name.endswith(".gz"):
        name, formats = name[:-3], [GZIP_FORMAT]
    elif name.endswith(".bz2"):
        # EDAM has no bzip2 format.
        name = name[:-4]
    if "." in name and (fmt := EDAM_FORMATS.get(name.rsplit(".", 1)[1])):
        formats.insert(0, fmt)
    download = {"@type": "DataDownload", "contentUrl": url}
    if formats:
        download["encodingFormat"] = formats[0] if len(formats) == 1 else formats
    return download


# The only GSM fields a parent GSE document reads. Keep in sync with
# parse_series_sample: a field missing here is silently absent from every GSE.
_GSM_SUMMARY_FIELDS = frozenset(
    {
        "!Sample_geo_accession",
        "!Sample_type",
        "!Sample_library_source",
    }
)
_GSM_CHARACTERISTICS_PREFIX = "!Sample_characteristics"


def _store_soft_value(result, key, value):
    """Store a SOFT field, promoting to a list when the key repeats."""
    if key in result:
        if isinstance(result[key], list):
            result[key].append(value)
        else:
            result[key] = [result[key], value]
    else:
        result[key] = value


def parse_soft_series(filepath):
    """
    Parse a GEO SOFT series file into a dictionary.
    Each key is the SOFT field (e.g., '!Series_title'), value is a list if repeated, or a string.
    """
    result = {}
    with open(filepath, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("^"):
                continue
            if "=" in line:
                key, value = line.split("=", 1)
                _store_soft_value(result, key.strip(), value.strip())
    return result


def platform_title(gpl_dir, gpl, titles):
    """!Platform_title of a platform that isn't virtual; None when the dump has no record for it.

    Dumps made before the dumper kept PLATFORM records have no gpl folder.
    """
    if gpl not in titles:
        path = os.path.join(gpl_dir, gpl[:3] + gpl[3:].zfill(6)[:3] + "nnn", f"{gpl}.txt")
        platform = parse_soft_series(path) if os.path.exists(path) else {}
        # A virtual platform (sequencing, SAGE) names a technique and an organism, not an instrument.
        titles[gpl] = platform.get("!Platform_title") if platform.get("!Platform_distribution") != "virtual" else None
    return titles[gpl]


def parse_gsm_summary(filepath):
    """
    Parse only the GSM fields a parent GSE document consumes.
    Equivalent to parse_soft_series restricted to _GSM_SUMMARY_FIELDS and
    !Sample_characteristics*, without materializing protocols and the rest.
    """
    result = {}
    with open(filepath, encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line.startswith("!Sample_") or "=" not in line:
                continue
            key, value = line.split("=", 1)
            key = key.strip()
            if key not in _GSM_SUMMARY_FIELDS and not key.startswith(_GSM_CHARACTERISTICS_PREFIX):
                continue
            _store_soft_value(result, key, value.strip())
    return result


def parse_gsm(data_folder):
    """
    Parse a GEO SOFT platform file into a dictionary.
    Each key is the SOFT field (e.g., '!Platform_title'), value is a list if repeated, or a string.
    """

    gse_dir = os.path.join(data_folder, "gsm")
    records = get_records(gse_dir)
    with open(Path(__file__).resolve().parent / "sex_mappings.json", "r") as f:
        sex_mapping = json.load(f)
    with open(Path(__file__).resolve().parent / "gsm_nde_mapping.json", "r") as f:
        nde_mapping = json.load(f)
    with open(Path(__file__).resolve().parent / "mapping_dict.json", "r") as f:
        sample_mapping = json.load(f)
    gpl_dir, platform_titles = os.path.join(data_folder, "gpl"), {}

    for item in records:
        if not item.get("!Sample_geo_accession"):
            continue
        _id = item.get("!Sample_geo_accession")
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + _id
        output = {
            "@context": "http://schema.org/",
            "@type": "Sample",
            "_id": _id.casefold(),
            "identifier": _id,
            "url": url,
            "distribution": [{"@type": "DataDownload", "contentUrl": url}],
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "NCBI Gene Expression Omnibus (NCBI GEO)",
                "url": "https://www.ncbi.nlm.nih.gov/geo/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "additionalType": "ExperimentalRunSample",
            "conditionsOfAccess": "Open",
        }

        if name := item.get("!Sample_title"):
            output["name"] = name

        for key in sorted(k for k in item if k.startswith("!Sample_source_name_ch")):
            for source_name in item[key] if isinstance(item[key], list) else [item[key]]:
                if source_name != name:
                    insert_value(output, "alternateName", source_name)

        if date_published := item.get("!Sample_status"):
            date_str = date_published.replace("Public on ", "")
            try:
                dt = dateutil.parser.parse(date_str, ignoretz=True).date().isoformat()
                output["datePublished"] = dt
            except Exception as e:
                logger.warning(f"Error parsing date '{date_str}': {e}")

        if date_created := item.get("!Sample_submission_date"):
            try:
                dt = dateutil.parser.parse(date_created, ignoretz=True).date().isoformat()
                output["dateCreated"] = dt
            except Exception as e:
                logger.warning(f"Error parsing date '{date_created}': {e}")

        if date_modified := item.get("!Sample_last_update_date"):
            try:
                dt = dateutil.parser.parse(date_modified, ignoretz=True).date().isoformat()
                output["dateModified"] = dt
            except Exception as e:
                logger.warning(f"Error parsing date '{date_modified}': {e}")

        if sample_types := sample_type_names(item.get("!Sample_type")):
            output["sampleType"] = [{"name": s, "@type": "DefinedTerm"} for s in sample_types]

        if description := item.get("!Sample_description"):
            if isinstance(description, list):
                output["description"] = " ".join(description)
            else:
                output["description"] = description

        if sample_process := item.get("!Sample_data_processing"):
            if isinstance(sample_process, list):
                output["sampleProcess"] = " ".join(sample_process)
            else:
                output["sampleProcess"] = sample_process

        if author := item.get("!Sample_contact_name"):
            output["author"] = {"@type": "Person", "name": get_full_name(author)}
            if affiliation := item.get("!Sample_contact_institute"):
                output["author"]["affiliation"] = {"@type": "Organization", "name": affiliation}

        for key in sorted(k for k in item if k.startswith("!Sample_biomaterial_provider_ch")):
            providers = item[key] if isinstance(item[key], list) else [item[key]]
            for provider in providers:
                insert_value(output, "collector", {"@type": "Organization", "name": provider})

        species = []
        for key in sorted(k for k in item if k.startswith("!Sample_organism_ch")):
            channel = key[len("!Sample_organism_ch") :]
            for term in build_species(item[key], item.get(f"!Sample_taxid_ch{channel}")):
                if term not in species:
                    species.append(term)
        if species:
            output["species"] = species

        if instrument := item.get("!Sample_instrument_model"):
            if isinstance(instrument, list):
                output["instrument"] = [{"@type": "DefinedTerm", "name": i} for i in instrument]
            else:
                output["instrument"] = {"@type": "DefinedTerm", "name": instrument}
        elif isinstance(gpl := item.get("!Sample_platform_id"), str) and (
            title := platform_title(gpl_dir, gpl, platform_titles)
        ):
            # Array samples have no instrument model; their platform names the array.
            output["instrument"] = {
                "@type": "DefinedTerm",
                "name": title,
                "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + gpl,
            }

        mts = []

        if mt := item.get("!Sample_library_selection"):
            if isinstance(mt, list):
                for m in mt:
                    mts.append({"@type": "DefinedTerm", "name": m})
            else:
                mts.append({"@type": "DefinedTerm", "name": mt})

        if mt := item.get("!Sample_library_strategy"):
            if isinstance(mt, list):
                for m in mt:
                    mts.append({"@type": "DefinedTerm", "name": m})
            else:
                mts.append({"@type": "DefinedTerm", "name": mt})

        if mts:
            output["measurementTechnique"] = mts

        if sample_type := item.get("!Sample_library_source"):
            if "sampleType" not in output:
                output["sampleType"] = []
            if isinstance(sample_type, list):
                output["sampleType"].extend([{"name": s, "@type": "DefinedTerm"} for s in sample_type])
            else:
                output["sampleType"].append({"name": sample_type, "@type": "DefinedTerm"})

        if relations := item.get("!Sample_relation"):
            relations = relations if isinstance(relations, list) else [relations]
            if same_as := [r.split(": ", 1)[1] for r in relations if r.startswith(SAME_AS_RELATIONS)]:
                output["sameAs"] = same_as

        if is_basis_for := item.get("!Sample_series_id"):
            if isinstance(is_basis_for, list):
                output["isBasisFor"] = [
                    {
                        "@type": "Dataset",
                        "identifier": sid,
                        "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + sid,
                    }
                    for sid in is_basis_for
                ]
            else:
                output["isBasisFor"] = {
                    "@type": "Dataset",
                    "identifier": is_basis_for,
                    "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + is_basis_for,
                }

        for key, value in item.items():
            if key.startswith("!Sample_characteristics"):
                parse_sample_characteristics(output, value, sample_mapping, nde_mapping, sex_mapping)

            if "protocol" in key.lower() or key.startswith("!Sample_molecule"):
                if isinstance(value, list):
                    sample_process = " ".join(value)
                else:
                    sample_process = value
                if "sampleProcess" in output and output["sampleProcess"]:
                    if isinstance(output["sampleProcess"], list):
                        output["sampleProcess"] = " ".join(output["sampleProcess"])
                    output["sampleProcess"] = output["sampleProcess"] + " " + sample_process
                else:
                    output["sampleProcess"] = sample_process

            if key.startswith("!Sample_supplementary_file"):
                for v in value if isinstance(value, list) else [value]:
                    # GEO writes NONE for a sample without files.
                    if v.startswith(FILE_URL_SCHEMES):
                        insert_value(output, "distribution", file_download(v))

        yield output


def get_records(data_folder):
    for root, dirs, _ in os.walk(data_folder):
        for dir in dirs:
            logger.info(dir)
            dirpath = os.path.join(root, dir)
            for file in os.listdir(dirpath):
                # logger.info(file)
                if file.endswith(".txt"):
                    fpath = os.path.join(dirpath, file)
                    try:
                        item = parse_soft_series(fpath)
                        yield item
                    except Exception as e:
                        logger.error(f"Error parsing {fpath}: {e}")


def find_gsm_file(data_folder, acc):
    # Extract prefix (GSE/GSM) and numeric part
    prefix = acc[:3]
    num = acc[3:]
    # Pad numeric part to at least 3 digits for nnn, or 6 for full
    padded = num.zfill(6)
    subdir = prefix + padded[:3] + "nnn"
    subdir_path = os.path.join(data_folder, subdir)
    file_path = os.path.join(subdir_path, f"{acc}.txt")
    if os.path.exists(file_path):
        return file_path
    else:
        logger.warning(f"GSM file not found: {file_path}")
        return None


def parse_series_sample(item, sample, sample_mapping, nde_mapping, sex_mapping):
    """
    Given a GEO Series item and an output dictionary, parse for the sample field in the dataset
    """
    if not item.get("!Sample_geo_accession"):
        return
    sample_elements = sample["aggregateElement"]
    insert_value(
        sample_elements,
        "url",
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + item.get("!Sample_geo_accession"),
    )
    for s in sample_type_names(item.get("!Sample_type")):
        insert_value(sample_elements, "sampleType", {"name": s, "@type": "DefinedTerm"})

    if sample_type := item.get("!Sample_library_source"):
        if isinstance(sample_type, list):
            for s in sample_type:
                insert_value(sample_elements, "sampleType", {"name": s, "@type": "DefinedTerm"})
        else:
            insert_value(sample_elements, "sampleType", {"name": sample_type, "@type": "DefinedTerm"})

    for key, value in item.items():
        if key.startswith("!Sample_characteristics"):
            parse_series_sample_characteristics(sample_elements, value, sample_mapping, nde_mapping, sex_mapping)


def parse_gse(data_folder):
    """
    Parse a GEO SOFT platform file into a dictionary.
    Each key is the SOFT field (e.g., '!Platform_title'), value is a list if repeated, or a string.
    """
    with open(Path(__file__).resolve().parent / "sex_mappings.json", "r") as f:
        sex_mapping = json.load(f)
    with open(Path(__file__).resolve().parent / "gse_nde_mapping.json", "r") as f:
        nde_mapping = json.load(f)
    with open(Path(__file__).resolve().parent / "mapping_dict.json", "r") as f:
        sample_mapping = json.load(f)

    gse_dir = os.path.join(data_folder, "gse")
    records = get_records(gse_dir)
    for item in records:
        if not item.get("!Series_geo_accession"):
            continue
        _id = item.get("!Series_geo_accession")
        url = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + _id
        output = {
            "@context": "http://schema.org/",
            "@type": "Dataset",
            "_id": _id.casefold(),
            "identifier": _id,
            "url": url,
            "distribution": {"@type": "DataDownload", "contentUrl": url},
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "NCBI Gene Expression Omnibus (NCBI GEO)",
                "url": "https://www.ncbi.nlm.nih.gov/geo/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "conditionsOfAccess": "Open",
        }

        if gsm_ids := item.get("!Series_sample_id"):
            sample = {
                "@type": "SampleCollection",
                "itemListElement": [],
                "aggregateElement": {},
                "numberOfItems": {"@type": "QuantitativeValue", "value": 0, "unitText": "sample"},
            }
            gsm_dir = os.path.join(data_folder, "gsm")
            if not isinstance(gsm_ids, list):
                gsm_ids = [gsm_ids]
            for gsm_id in gsm_ids:
                sample["itemListElement"].append(
                    {
                        "@type": "Sample",
                        "identifier": gsm_id,
                        "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + gsm_id,
                        "_id": gsm_id.casefold(),
                    }
                )
                sample["numberOfItems"]["value"] += 1
                gsm_file = find_gsm_file(gsm_dir, gsm_id)
                try:
                    sample_item = parse_gsm_summary(gsm_file)
                    parse_series_sample(sample_item, sample, sample_mapping, nde_mapping, sex_mapping)
                except Exception as e:
                    logger.error(f"Error parsing GSM file {gsm_file}: {e}")
                    logger.error(traceback.format_exc())
                    continue

            # The tags mapping_dict.json sends to variableMeasured are the series' measured variables.
            if variables := sample["aggregateElement"].pop("variableMeasured", None):
                output["variableMeasured"] = variables
            if sample.get("itemListElement"):
                # logger.info(f"gse_id: {output['_id']}")
                # logger.info(f"sample: {sample}")
                output["sample"] = sample

        if name := item.get("!Series_title"):
            output["name"] = name

        if date_published := item.get("!Series_status"):
            date_str = date_published.replace("Public on ", "")
            try:
                dt = dateutil.parser.parse(date_str, ignoretz=True).date().isoformat()
                output["datePublished"] = dt
            except Exception as e:
                logger.warning(f"Error parsing date '{date_str}': {e}")

        if date_created := item.get("!Series_submission_date"):
            try:
                dt = dateutil.parser.parse(date_created, ignoretz=True).date().isoformat()
                output["dateCreated"] = dt
            except Exception as e:
                logger.warning(f"Error parsing date '{date_created}': {e}")

        if date_modified := item.get("!Series_last_update_date"):
            try:
                dt = dateutil.parser.parse(date_modified, ignoretz=True).date().isoformat()
                output["dateModified"] = dt
            except Exception as e:
                logger.warning(f"Error parsing date '{date_modified}': {e}")

        if pmids := item.get("!Series_pubmed_id"):
            if isinstance(pmids, list):
                output["pmids"] = ",".join(pmids)
            else:
                output["pmids"] = pmids
        elif links := item.get("!Series_web_link"):
            # Without a PubMed id, the series' web links are its citations.
            pmids, citations = [], []
            for link in links if isinstance(links, list) else [links]:
                if m := PUBMED_URL.match(link):
                    pmids.append(m.group(1))
                elif m := DOI_URL.match(link):
                    citations.append({"@type": "ScholarlyArticle", "doi": m.group(1)})
                else:
                    citations.append({"@type": "CreativeWork", "url": link})
            if pmids:
                output["pmids"] = ",".join(pmids)
            if citations:
                output["citation"] = citations

        if descriptions := item.get("!Series_summary"):
            if isinstance(descriptions, list):
                output["description"] = " ".join(descriptions)
            else:
                output["description"] = descriptions

        if description := item.get("!Series_overall_design"):
            if isinstance(description, list):
                output["description"] = (output.get("description", "") + " " + " ".join(description)).strip()
            else:
                output["description"] = (output.get("description", "") + " " + description).strip()

        if mt := item.get("!Series_type"):
            if isinstance(mt, list):
                output["measurementTechnique"] = [{"@type": "DefinedTerm", "name": m} for m in mt]
            else:
                output["measurementTechnique"] = {"@type": "DefinedTerm", "name": mt}

        if authors := item.get("!Series_contributor"):
            if isinstance(authors, list):
                output["author"] = [{"@type": "Person", "name": get_full_name(a)} for a in authors]
            else:
                output["author"] = [{"@type": "Person", "name": get_full_name(authors)}]
        elif contacts := item.get("!Series_contact_name"):
            # Series without contributors, such as SuperSeries, name only the submitting contact.
            contacts = contacts if isinstance(contacts, list) else [contacts]
            output["author"] = [{"@type": "Person", "name": get_full_name(c)} for c in contacts]
            if isinstance(institute := item.get("!Series_contact_institute"), str):
                for author in output["author"]:
                    author["affiliation"] = {"@type": "Organization", "name": institute}

        if institutes := item.get("!Series_contact_institute"):
            if isinstance(institutes, list):
                output["sdPublisher"] = [{"@type": "Organization", "name": i} for i in institutes]
            else:
                output["sdPublisher"] = [{"@type": "Organization", "name": institutes}]

        if files := item.get("!Series_supplementary_file"):
            files = files if isinstance(files, list) else [files]
            downloads = [file_download(f) for f in files if f.startswith(FILE_URL_SCHEMES)]
            if downloads:
                output["distribution"] = [output["distribution"], *downloads]

        if species := build_species(item.get("!Series_platform_organism"), item.get("!Series_platform_taxid")):
            output["species"] = species

        if bioprojects := build_bioprojects(
            item.get("!Series_relation"), output.get("name"), item.get("!Series_gp_id")
        ):
            output["isBasedOn"] = bioprojects

        if relations := item.get("!Series_relation"):
            relations = relations if isinstance(relations, list) else [relations]
            # "SubSeries of: GSE248798" names the SuperSeries this series belongs to;
            # a SuperSeries lists each of its SubSeries as "SuperSeries of: GSE252444".
            for label, field in (("SubSeries of: ", "isPartOf"), ("SuperSeries of: ", "hasPart")):
                if series := [r.split(": ", 1)[1] for r in relations if r.startswith(label)]:
                    output[field] = [
                        {
                            "@type": "Dataset",
                            "identifier": acc,
                            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=" + acc,
                        }
                        for acc in series
                    ]

        yield output
