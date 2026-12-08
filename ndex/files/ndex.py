import datetime
import json
import logging
import math
import os
import re

import ndex2.client as nc
import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

technique_lookup = {
    "Pathway Figure OCR": {
        "@type": "DefinedTerm",
        "name": "image processing",
        "url": "http://purl.obolibrary.org/obo/NCIT_C17606",
    },
    "https://www.biorxiv.org/content/10.1101/2020.05.29.124503v1.full": {
        "@type": "DefinedTerm",
        "name": "image processing",
        "url": "http://purl.obolibrary.org/obo/NCIT_C17606",
    },
    "OSLOM clustering": {
        "@type": "DefinedTerm",
        "name": "cluster analysis",
        "url": "http://purl.obolibrary.org/obo/NCIT_C63918",
    },
    "Database Integration": {
        "@type": "DefinedTerm",
        "name": "data integration and warehousing",
        "url": "http://edamontology.org/topic_3366",
    },
    "Literature Curation": {
        "@type": "DefinedTerm",
        "name": "curation",
        "url": "http://purl.obolibrary.org/obo/NCIT_C48292",
    },
    "NCMine (Tadaka &  Kinoshita, 2016)": {
        "@type": "DefinedTerm",
        "name": "cluster analysis",
        "url": "http://purl.obolibrary.org/obo/NCIT_C63918",
    },
    "STRING": {"@type": "DefinedTerm", "name": "string", "url": "http://purl.obolibrary.org/obo/MI_1014"},
    "coexpression analysis": {
        "@type": "DefinedTerm",
        "name": "coexpression",
        "url": "http://purl.obolibrary.org/obo/MI_2231",
    },
    "FAIRE-seq": {"@type": "DefinedTerm", "name": "FAIRE-seq", "url": "http://www.ebi.ac.uk/efo/EFO_0004428"},
    "STRING v11 (Szklarczyk et al 2019)": {
        "@type": "DefinedTerm",
        "name": "string",
        "url": "http://purl.obolibrary.org/obo/MI_1014",
    },
    "NCMine": {"@type": "DefinedTerm", "name": "cluster analysis", "url": "http://purl.obolibrary.org/obo/NCIT_C63918"},
    "R": {
        "@type": "DefinedTerm",
        "name": "computational method",
        "url": "http://www.bioassayontology.org/bao#BAO_0002094",
    },
    "RCy3": {
        "@type": "DefinedTerm",
        "name": "computational method",
        "url": "http://www.bioassayontology.org/bao#BAO_0002094",
    },
    "SPARQL": {
        "@type": "DefinedTerm",
        "name": "computational method",
        "url": "http://www.bioassayontology.org/bao#BAO_0002094",
    },
    "Cytoscape": {
        "@type": "DefinedTerm",
        "name": "cytoscape network analysis",
        "url": "http://www.bioassayontology.org/bao#BAO_0002362",
    },
    "computationally inferred PPI interactome using an interolog and domain-based approach": {
        "@type": "DefinedTerm",
        "name": "computational method",
        "url": "http://www.bioassayontology.org/bao#BAO_0002094",
    },
    "CRISPR screen": {
        "@type": "DefinedTerm",
        "name": "CRISPR/Cas9 method",
        "url": "http://www.bioassayontology.org/bao#BAO_0010249",
    },
    "Bayesian network (SiGN-BN)": {
        "@type": "DefinedTerm",
        "name": "Bayesian approach",
        "url": "http://purl.obolibrary.org/obo/NCIT_C142403",
    },
    "Bayesian": {
        "@type": "DefinedTerm",
        "name": "Bayesian approach",
        "url": "http://purl.obolibrary.org/obo/NCIT_C142403",
    },
    "Cytoscape v3.9": {
        "@type": "DefinedTerm",
        "name": "cytoscape network analysis",
        "url": "http://www.bioassayontology.org/bao#BAO_0002362",
    },
    "CRISPR screening": {
        "@type": "DefinedTerm",
        "name": "CRISPR/Cas9 method",
        "url": "http://www.bioassayontology.org/bao#BAO_0010249",
    },
}


VALID_NETWORK_SETS = {
    "bdba6a7a-488a-11ec-b3be-0ac135e8bacf",  # INDRA-GO
    "453c1c63-5c10-11e9-9f06-0ac135e8bacf",  # WikiPathways (Homo sapiens)
    "0e7da362-e594-11ef-8e41-005056ae3c32",  # Gene Ontology (GO-CAMs)
    "224d4de6-e23f-11ea-99da-0ac135e8bacf",  # HiDef
    "78db519f-eb1d-11eb-b666-0ac135e8bacf",  # Swaney (Science 2021)
    "0bd21f41-cd02-11ea-aaef-0ac135e8bacf",  # Zhang (bioinformatics 2018)
    "2c200d22-e2fe-11ea-99da-0ac135e8bacf",  # Patrick (cell systems 2018)
}


def get_valid_network_ids():
    """
    Iterates over each network set in VALID_NETWORK_SETS, calls the NDEx API,
    and collects network IDs from the 'networks' array in each response.

    Returns:
        A dict of network ID -> isPartOf object for its network set (None for a network listed directly).
    """
    base_url = "https://www.ndexbio.org/v2/networkset/"
    valid_networks = {}

    for network_set_id in VALID_NETWORK_SETS:
        if network_set_id == "78db519f-eb1d-11eb-b666-0ac135e8bacf":
            # Swaney (Science 2021) is a network, not a network set
            valid_networks[network_set_id] = None
            continue
        url = base_url + network_set_id
        logger.info(f"Fetching network set: {network_set_id} from {url}")
        try:
            response = requests.get(url, timeout=10)
            if response.status_code == 200:
                data = response.json()
                network_set = {
                    "@type": "CreativeWork",
                    "identifier": network_set_id,
                    "url": f"https://www.ndexbio.org/folders/{network_set_id}",
                }
                if set_name := data.get("name"):
                    network_set["name"] = set_name
                for network_id in data.get("networks", []):
                    valid_networks[network_id] = network_set
                logger.info(f"Fetched {len(data.get('networks', []))} networks from {url}")
            else:
                logger.error(f"Failed to fetch {url}: HTTP {response.status_code}")
        except Exception as e:
            logger.error(f"Exception occurred while fetching {url}: {e}")

    return valid_networks


def strip_html_tags(text: str) -> str:
    """Return text with any HTML tags removed."""
    return re.sub(r"<[^>]*>", "", text)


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


def convert_to_pmid(identifier: str) -> str:
    """
    Given an identifier (PMID, DOI, or URL), use the NCBI ID Converter API
    to convert it to a PMID if possible.

    If the identifier is already numeric (assumed to be a PMID), it's returned as is.
    """
    # If already a numeric PMID, return it
    if identifier.isdigit():
        return identifier

    base_url = "https://www.ncbi.nlm.nih.gov/pmc/utils/idconv/v1.0/"
    email = os.environ.get("NDEX_EMAIL")
    params = {"ids": identifier, "format": "json", "tool": "niaid-data-ecosystem", "email": email}
    try:
        logger.info(f"Converting identifier {identifier} to PMID")
        response = requests.get(base_url, params=params, timeout=10)
        if response.status_code == 200:
            data = response.json()
            records = data.get("records", [])
            logger.info(f"Received {len(records)} records for identifier {identifier}")
            if records:
                logger.info(f"Records: {records}")
                # The API returns a list of records; we take the first one.
                record = records[0]
                pmid = record.get("pmid")
                if pmid:
                    logger.info(f"Converted {identifier} to PMID: {pmid}")
                    return str(pmid)
    except Exception as e:
        print(f"Error converting identifier {identifier}: {e}")
    return None


def process_reference(ref: str) -> tuple:
    """
    Processes a reference string to extract identifiers and converts them
    to PMIDs (if possible). Also extracts any extra URL or non-PubMed identifiers.
    If no identifier matches are found but there is still text remaining (after
    stripping any HTML), then that text is returned as a description.

    Returns a tuple of:
      - PMIDs (as a comma-separated string)
      - Extra URL found (if any)
      - A fallback description (if no identifiers/URLs were found)
      - DOI found (if any)
    """
    pmid_set = set()
    extra_url = None
    logger.info(f"Processing reference: {ref}")

    # Capture a PubMed link (supporting both NCBI and pubmed domains).
    pubmed_url_match = re.search(
        r'href=["\']https?://(?:www\.)?(?:ncbi\.nlm\.nih\.gov/pubmed|pubmed\.ncbi\.nlm\.nih\.gov)/(\d+)(?:/?)["\']',
        ref,
        re.IGNORECASE,
    )
    if pubmed_url_match:
        found_pmid = pubmed_url_match.group(1)
        logger.info(f"Found PubMed URL PMID: {found_pmid}")
        pmid_set.add(found_pmid)

    # Capture a PMC link from the href attribute.
    pmc_url_match = re.search(
        r'href=["\']https?://(?:www\.)?ncbi\.nlm\.nih\.gov/pmc/articles/PMC(\d+)(?:/?)["\']', ref, re.IGNORECASE
    )
    if pmc_url_match:
        found_pmcid = pmc_url_match.group(1)
        logger.info(f"Found PMC URL PMCID: {found_pmcid}")
        pmid_from_pmcid = convert_to_pmid(found_pmcid)
        if pmid_from_pmcid:
            pmid_set.add(pmid_from_pmcid)

    # Strip HTML tags from the reference
    clean_ref = re.sub(r"<[^>]+>", "", ref)

    # Look for a textual PMID or pubmed identifier.
    pmid_match = re.search(r"(?:PMID|pubmed)[:\s]*(\d+)", clean_ref, re.IGNORECASE)
    if pmid_match:
        found_pmid = pmid_match.group(1)
        logger.info(f"Found textual PMID: {found_pmid}")
        pmid_set.add(found_pmid)

    # Look for a textual PMCID.
    pmcid_match = re.search(r"PMCID[:\s]*PMC(\d+)", clean_ref, re.IGNORECASE)
    if pmcid_match:
        found_pmcid = pmcid_match.group(1)
        logger.info(f"Found textual PMCID: {found_pmcid}")
        pmid_from_pmcid = convert_to_pmid(found_pmcid)
        if pmid_from_pmcid:
            pmid_set.add(pmid_from_pmcid)

    # Look for a DOI (allowing for URL-encoded characters and optional dx.).
    found_doi = None
    doi_match = re.search(
        r"(?:https?://(?:dx\.)?(?:doi\.org)/)?(10\.\d{4,9}/[-._;()/:A-Z0-9%]+)", clean_ref, re.IGNORECASE
    )
    if doi_match:
        found_doi = doi_match.group(1)
        # drop trailing punctuation and an unmatched closing parenthesis, e.g. "(Doi: 10.1093/brain/awae272)"
        while found_doi[-1] in ".;" or (found_doi[-1] == ")" and found_doi.count(")") > found_doi.count("(")):
            found_doi = found_doi[:-1]
        logger.info(f"Found DOI: {found_doi}")
        pmid_from_doi = convert_to_pmid(found_doi)
        if pmid_from_doi:
            pmid_set.add(pmid_from_doi)

    # Look for any other URLs in the cleaned reference.
    url_match = re.search(r'(https?://[^\s"<]+)', clean_ref, re.IGNORECASE)
    if url_match:
        url = url_match.group(1)
        # Exclude URLs for DOI, PMC, or PubMed.
        if not any(x in url.lower() for x in ["doi", "pmc", "pubmed"]):
            logger.info(f"Found extra URL: {url}")
            extra_url = url

    # If no identifiers or URLs were found, use the remaining cleaned reference as a description.
    description = ""
    if not pmid_set and not extra_url:
        remaining_text = clean_ref.strip()
        if remaining_text:
            description = remaining_text

    return ",".join(sorted(pmid_set)), extra_url, description, found_doi


def process_networks(networks, valid_network_ids):
    for raw_network in networks.get("networks", []):
        network = {k.lower(): v for k, v in raw_network.items()}
        properties_dict = {prop["predicateString"].lower(): prop["value"] for prop in raw_network.get("properties", [])}
        # list_of_* attribute values are served as JSON-encoded strings
        list_properties = {
            prop["predicateString"].lower()
            for prop in raw_network.get("properties", [])
            if str(prop.get("dataType", "")).startswith("list_of_")
        }

        def get_value(*keys):
            for key in keys:
                lkey = key.lower()
                if lkey in network:
                    return network[lkey]
                if lkey in properties_dict:
                    return properties_dict[lkey]
            return None

        def add_species(raw_value, seen, species_list):
            if not raw_value:
                return
            for token in raw_value.split(","):
                token = token.strip()
                if not token or token.isdigit():
                    continue
                if "human" in token.lower():
                    token = "human"
                if token not in seen:
                    species_list.append({"@type": "DefinedTerm", "name": token})
                    seen.add(token)

        output = {
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "The Network Data Exchange (NDEx)",
                "url": "https://www.ndexbio.org/",
                "versionDate": datetime.date.today().isoformat(),
            },
            "@type": "Dataset",
        }

        if external_id := get_value("externalId"):
            output["identifier"] = external_id
            output["url"] = f"https://www.ndexbio.org/viewer/networks/{external_id}"
            output["includedInDataCatalog"]["archivedAt"] = f"https://www.ndexbio.org/viewer/networks/{external_id}"
            output["_id"] = f"ndex_{external_id}"
        else:
            logger.warning("Network missing externalId")
            logger.warning(network)
            continue

        if get_value("isDeleted"):
            logger.warning(f"Network {external_id} is deleted")
            continue

        if name := get_value("name"):
            output["name"] = name
        if description := get_value("description"):
            output["description"] = description

        if creation_time := get_value("creationTime"):
            output["dateCreated"] = datetime.datetime.fromtimestamp(int(creation_time) / 1000).isoformat()

        if modification_time := get_value("modificationTime"):
            output["dateModified"] = datetime.datetime.fromtimestamp(int(modification_time) / 1000).isoformat()
        elif properties_modification_time := get_value("lastmodifieddate", "ndex:modificationTime"):
            output["dateModified"] = properties_modification_time

        if visibility := get_value("visibility"):
            output["conditionsOfAccess"] = "Open" if visibility == "PUBLIC" else "Restricted"
        elif properties_visibility := get_value("visibility"):
            if properties_visibility is False:
                output["conditionsOfAccess"] = "Open"

        # cxFileSize/cx2FileSize match the downloads for networks without cxFormat. For cxFormat "cx2"
        # networks they are often stale upload-time sizes, and the accurate ones can't be told apart.
        sizes_match_downloads = not get_value("cxFormat")
        cx_distribution = {
            "@type": "DataDownload",
            "contentUrl": f"https://www.ndexbio.org/v2/network/{external_id}",
            "encodingFormat": "cx",
        }
        if sizes_match_downloads and (cx_file_size := format_size(get_value("cxFileSize"))):
            cx_distribution["contentSize"] = cx_file_size
        cx2_distribution = {
            "@type": "DataDownload",
            "contentUrl": f"https://www.ndexbio.org/v3/networks/{external_id}",
            "encodingFormat": "cx2",
        }
        if sizes_match_downloads and (cx2_file_size := format_size(get_value("cx2FileSize"))):
            cx2_distribution["contentSize"] = cx2_file_size
        output["distribution"] = [cx_distribution, cx2_distribution]

        if network_set := valid_network_ids.get(external_id):
            output["isPartOf"] = dict(network_set)

        author = {"@type": "Person"}
        if author_name := get_value("author", "rightsHolder", "owner", "bel:author", "Author"):
            author["name"] = strip_html_tags(author_name)
        if author:
            output["author"] = author

        health_condition_list = []
        if disease := get_value("disease"):
            # link text -> DOID number, from links like ...?obo_id=DOID%3A12347
            doids = {
                strip_html_tags(link_text).strip(): doid
                for doid, link_text in re.findall(
                    r"<a\s[^>]*href=[\"'][^\"']*DOID(?:%3A|:|_)(\d+)[^>]*>(.*?)</a>", disease, re.IGNORECASE
                )
            }
            disease_text = strip_html_tags(disease)
            for item in disease_text.split(","):
                cleaned_name = item.strip()
                if cleaned_name:
                    health_condition = {"@type": "DefinedTerm", "name": cleaned_name}
                    if doid := doids.get(cleaned_name):
                        health_condition["identifier"] = doid
                        health_condition["inDefinedTermSet"] = "DOID"
                        health_condition["url"] = f"http://purl.obolibrary.org/obo/DOID_{doid}"
                    health_condition_list.append(health_condition)
        if properties_disease := get_value("diseases_id"):
            for disease_item in properties_disease:
                cleaned_name = strip_html_tags(disease_item).strip()
                if cleaned_name:
                    health_condition_list.append({"@type": "DefinedTerm", "name": cleaned_name})
        if health_condition_list:
            output["healthCondition"] = health_condition_list

        species_list = []
        seen_species = set()
        for field in ["organism", "species", "idmapper.species", "species_common_name", "ORGANISM"]:
            value = get_value(field)
            add_species(value, seen_species, species_list)
        if species_list:
            output["species"] = species_list

        if reference := get_value("reference"):
            pmids, extra_url, desc, doi = process_reference(reference)
            if pmids:
                output["pmids"] = pmids
            if extra_url:
                output["citation"] = {
                    "@type": "CreativeWork",
                    "url": extra_url,
                    "description": f"{output['name']} is found accessible at {extra_url}",
                }
            elif doi and not pmids:
                # the hub citations stage resolves citation.doi to a PMID
                output["citation"] = {"@type": "ScholarlyArticle", "doi": doi}
                if desc:
                    output["citation"]["description"] = desc
            elif desc:
                output["citation"] = {"@type": "CreativeWork", "description": desc}

        # Process other related fields (still added as isRelatedTo)
        is_related_to_list = []
        properties_is_related_to = {"@type": "CreativeWork"}
        if figure_title := get_value("figureTitle"):
            properties_is_related_to["name"] = figure_title
        if figure_link := get_value("figureLink"):
            properties_is_related_to["url"] = figure_link
        if len(properties_is_related_to) > 1:
            is_related_to_list.append(properties_is_related_to)
        if uri := get_value("uri"):
            is_related_to_list.append({"@type": "CreativeWork", "url": uri})
        if is_related_to_list:
            output["isRelatedTo"] = is_related_to_list

        if rights := get_value("rights"):
            output["license"] = rights
        elif properties_license := get_value("license"):
            output["license"] = properties_license
        elif properties_copyright := get_value("bel:copyright"):
            output["license"] = properties_copyright

        if doi := get_value("doi"):
            output["doi"] = doi

        def split_and_clean(raw_text):
            # strip HTML then split on commas or semicolons
            text = strip_html_tags(raw_text)
            parts = re.split(r"\s*[,;]\s*", text)
            return [p for p in parts if p]

        fields = ["labels", "network type", "networkType", "dc:type"]
        keywords = []
        seen = set()

        for field in fields:
            if value := get_value(field):
                if isinstance(value, str) and field.lower() in list_properties:
                    try:
                        decoded = json.loads(value)
                    except ValueError:
                        decoded = None
                    if isinstance(decoded, list):
                        value = [str(item) for item in decoded]
                values = value if isinstance(value, list) else [value]
                for raw in values:
                    for kw in split_and_clean(raw):
                        if kw not in seen:
                            seen.add(kw)
                            keywords.append(kw)

        if keywords:
            output["keywords"] = keywords

        same_as_list = []
        if wiki_pathways_iri := get_value("wikipathwaysIRI"):
            same_as_list.append(wiki_pathways_iri)
        if properties_uri := get_value("URI"):
            same_as_list.append(properties_uri)
        if kegg_pathways := get_value("KEGG_PATHWAY_LINK"):
            same_as_list.append(kegg_pathways)
        if same_as_list:
            same_as_list = [strip_html_tags(item) for item in same_as_list]
            output["sameAs"] = same_as_list

        sd_publisher_list = []
        if data_source := get_value("Data source"):
            sd_publisher_list.append({"@type": "DataCatalog", "name": data_source})
        if tcga_data_source := get_value("TCGA Data Source"):
            sd_publisher_list.append({"@type": "DataCatalog", "name": tcga_data_source})
        if properties_source := get_value("source"):
            sd_publisher_list.append({"@type": "DataCatalog", "name": properties_source})
        if sd_publisher_list:
            output["sdPublisher"] = sd_publisher_list

        if date := get_value("dc:date"):
            date_formatted = date.split(" ")[0]
            output["date"] = date_formatted

        is_based_on_dict = {"@type": "CreativeWork"}
        if properties_data_source := get_value("dataSource"):
            is_based_on_dict["url"] = properties_data_source
        if properties_source := get_value("Source"):
            is_based_on_dict["url"] = properties_source
        if was_derived_from := get_value("prov:wasDerivedFrom"):
            if "http" in was_derived_from:
                is_based_on_dict["url"] = was_derived_from
            elif "ftp://" in was_derived_from:
                ftp_url = re.search(r"ftp://[^ ]+", was_derived_from).group()
                is_based_on_dict["url"] = ftp_url
            else:
                is_based_on_dict["name"] = was_derived_from
        if len(is_based_on_dict) > 1:
            output["isBasedOn"] = is_based_on_dict

        if properties_treatment := get_value("Treatment"):
            output["variableMeasured"] = {"@type": "DefinedTerm", "name": properties_treatment}

        measurement_technique_list = []
        measurement_technique_identifiers = set()
        if properties_method := get_value("methods"):
            methods = re.split(r",(?![^()]*\))", properties_method)
            for method in methods:
                method = method.strip()
                if method in technique_lookup:
                    measurement_technique = technique_lookup[method]
                    identifier = (measurement_technique["name"], measurement_technique["url"])
                    if identifier not in measurement_technique_identifiers:
                        measurement_technique_list.append(measurement_technique)
                        measurement_technique_identifiers.add(identifier)
        if measurement_technique_list:
            output["measurementTechnique"] = measurement_technique_list

        # Default topicCategory remains unchanged.
        output["topicCategory"] = [
            {
                "@type": "DefinedTerm",
                "url": "http://edamontology.org/topic_0602",
                "identifier": "topic_0602",
                "name": "Molecular interactions, pathways and networks",
                "inDefinedTermSet": "EDAM",
            }
        ]

        # Only yield the record if it comes from one of the valid network sets or has a citation/pmid.
        if output["identifier"] not in valid_network_ids and ("citation" not in output and "pmids" not in output):
            logger.warning(
                f"Skipping network {output.get('identifier')} because it is not in a valid network set and has no reference"
            )
            continue

        yield output


def parse():
    logger.info("Starting NDEx parsing")
    # Initialize the NDEx client
    anon_ndex = nc.Ndex2("http://public.ndexbio.org")
    anon_ndex.update_status()

    def fetch_networks(start, size):
        return anon_ndex.search_networks(start=start, size=size)

    status = anon_ndex.status
    networks_count = status.get("networkCount")
    users_count = status.get("userCount")
    groups_count = status.get("groupCount")
    logger.info(f"anon client: {networks_count} networks, {users_count} users, {groups_count} groups")

    start = 0
    size = 1000
    networks = anon_ndex.search_networks(start=start, size=size)
    total_networks = networks.get("numFound", 0)
    logger.info(f"Found {total_networks} networks")

    valid_network_ids = get_valid_network_ids()
    logger.info(f"Found {len(valid_network_ids)} valid network IDs")

    while networks.get("networks"):
        for network in process_networks(networks, valid_network_ids):
            yield network
        start += 1
        logger.info(f"Retrieved {start * size} networks")
        networks = fetch_networks(start, size)
