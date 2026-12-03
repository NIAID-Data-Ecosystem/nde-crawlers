import datetime
import json
import logging
import re

import requests

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s", level=logging.INFO, datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger("nde-logger")

CATALOG_URL = "https://microbiomedb.org/mbio/app"
RECORD_URL = "https://microbiomedb.org/mbio/app/record/dataset/{}"
CATALOGS = {
    "ClinEpiDB": {"@type": "DataCatalog", "name": "ClinEpiDB", "url": "https://clinepidb.org/ce/app"},
    "MicrobiomeDB": {"@type": "DataCatalog", "name": "MicrobiomeDB", "url": CATALOG_URL},
}

# VEuPathDB access levels, mapped as the ClinEpiDB crawler maps them.
CONDITIONS_OF_ACCESS = {
    "public": "Open",
    "protected": "Restricted",
    "controlled": "Restricted",
    "prerelease": "Restricted",
}

# The host a study category names. Rodent, Insect and Veterinary each cover several species.
HOST_SPECIES = {"Human": "Homo sapiens"}


def _obi_term(name, number):
    return {
        "@type": "DefinedTerm",
        "name": name,
        "identifier": number,
        "url": f"http://purl.obolibrary.org/obo/OBI_{number}",
        "inDefinedTermSet": "OBI",
    }


AMPLICON_16S = _obi_term("16s ribosomal gene sequencing assay", "0002763")
METAGENOME = _obi_term("whole metagenome sequencing assay", "0002623")
METATRANSCRIPTOME = _obi_term("metatranscriptome profiling assay", "0002760")

DOI = re.compile(r"\b10\.\d{4,9}/[^\s\"<>]+")


def map_sequencing(card_points):
    """The sequencing a study's key facts state, as in "1091 stool samples; V4 region of 16S rRNA gene."

    Every study states it with the same phrases: "16S rRNA gene" for amplicon
    sequencing, "'shotgun' metagenomic sequencing" otherwise, and "... of RNA"
    for metatranscriptomics.
    """
    techniques = {}
    for point in card_points:
        if re.search(r"\b16S rRNA\b", point, re.IGNORECASE):
            techniques.setdefault(AMPLICON_16S["name"], AMPLICON_16S)
        if re.search(r"\bshotgun\W*metagenomic", point, re.IGNORECASE):
            term = METATRANSCRIPTOME if re.search(r"\bof RNA\b", point) else METAGENOME
            techniques.setdefault(term["name"], term)
    return [dict(term) for term in techniques.values()]


def parse():
    # mapping https://docs.google.com/spreadsheets/d/1uz1puYgLiiud2zuncXv43S1BkQvDNAeyl8pRiXgT14Y/edit?usp=sharing

    url = (
        "https://microbiomedb.org/mbio/service/record-types/dataset/searches/AllDatasets/reports/standard?"
        'reportConfig={"attributes":[acknowledgement,pmids,study_categories,description,type,institution,card_headline,'
        "contact,project_availability,study_access,email,is_species_scope,summary,card_points,dataset_id,build_number_introduced,"
        "short_display_name,display_name,dataset_name,primary_key,version,pmids_download,bulk_download_url,eda_study_id,"
        'short_attribution,is_public,eupath_release,caveat],"tables":[Contacts,DownloadVersion,Publications,'
        'AssociatedDatasets,HyperLinks],"attributeFormat":"text"}'
    )

    logger.info("Making request...")
    request = requests.get(url)
    logger.info("Request made. HTTP STATUS: %d", request.status_code)
    records = request.json()
    logger.info("Parsing records...")
    for count, record in enumerate(records["records"], start=1):
        if count % 1000 == 0:
            logger.info("Parsed %d records", count)

        output = {
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "MicrobiomeDB",
                "url": "https://microbiomedb.org/mbio/app",
                "versionDate": datetime.date.today().isoformat(),
            },
            "@context": "http://schema.org/",
            "@type": "Dataset",
            "_id": "MICROBIOME_" + record.get("displayName").replace(" ", "_").replace("(", "-").replace(")", "-"),
        }

        if record_id := record["id"]:
            if len(record_id) > 1:
                logger.warning("More than one record id found. Using first record id.")
            record_id = record_id[0].get("value")
            output["url"] = RECORD_URL.format(record_id)
            output["includedInDataCatalog"]["archivedAt"] = output["url"]
            output["identifier"] = record_id

        if record_name := record.get("displayName"):
            output["name"] = record_name

        # set up keywords list
        k = []
        if keywords := record["attributes"].get("study_categories"):
            keywords = json.loads(keywords)
            k = keywords + k
            if hosts := [HOST_SPECIES[category] for category in keywords if category in HOST_SPECIES]:
                output["species"] = [{"@type": "DefinedTerm", "name": host} for host in dict.fromkeys(hosts)]

        # type should only be a string
        if keyword := record["attributes"].get("type"):
            k.append(keyword)

        if k:
            output["keywords"] = k

        output_description = []

        if description := record["attributes"].get("description"):
            if isinstance(description, str):
                output_description.append(description)
            else:
                output_description.extend(description)

        if description := record["attributes"].get("card_points"):
            description = json.loads(description)
            if isinstance(description, str):
                output_description.append(description)
            else:
                output_description.extend(description)
            card_points = [description] if isinstance(description, str) else description
            if measurement_techniques := map_sequencing(card_points):
                output["measurementTechnique"] = measurement_techniques

        # Join all descriptions into one string
        if output_description:
            output["description"] = "\n".join(output_description)

        # MicrobiomeDB's attribution line names the study's PI; "TODO" marks one not yet written.
        attribution = (record["attributes"].get("short_attribution") or "").strip()
        if attribution and attribution.upper() != "TODO":
            output["creditText"] = attribution

        if coa := record["attributes"].get("study_access"):
            if conditions_of_access := CONDITIONS_OF_ACCESS.get(coa.casefold()):
                output["conditionsOfAccess"] = conditions_of_access
            else:
                logger.warning("Unknown study_access %r for %s, leaving conditionsOfAccess out", coa, record_id)

        if abstract := record["attributes"].get("summary"):
            output["abstract"] = abstract

        if alternate_name := record["attributes"].get("dataset_name"):
            output["alternateName"] = alternate_name

        if pmids := record["attributes"].get("pmids_download"):
            output["pmids"] = pmids
        # The card headline gives the paper's DOI. Cite it only for a study with no
        # PubMed IDs: PubMed already cites the same paper for the others.
        elif doi := DOI.search(record["attributes"].get("card_headline") or ""):
            doi = doi.group(0).rstrip(".,;)")
            output["citation"] = [{"@type": "ScholarlyArticle", "doi": doi, "url": f"https://doi.org/{doi}"}]

        # if distribution_content_url := record['attributes'].get('bulk_url_download'):
        #     output['distribution'] = {'contentUrl': distribution_content_url}

        # set up author field
        if authors := record["tables"].get("Contacts"):
            a_list = []
            for author in authors:
                a = {"@type": "Person"}
                if name := author.get("contact_name"):
                    a["name"] = name
                if affiliation := author.get("affiliation"):
                    a["affiliation"] = {"@type": "Organization", "name": affiliation}
                if a:
                    a_list.append(a)
            if a_list:
                output["author"] = a_list

        # set up distribution field
        if distributions := record["tables"].get("DownloadVersion"):
            d_list = []
            for distribution in distributions:
                d = {"@type": "DataDownload"}
                if date := distribution.get("release_date"):
                    date = datetime.datetime.strptime(date, "%Y-%b-%d").date().isoformat()
                    # Each version is its own download, unchanged after its release.
                    d["datePublished"] = d["dateModified"] = date
                if identifier := distribution.get("dataset_id"):
                    d["identifier"] = identifier
                if name := distribution.get("dataset_name"):
                    d["name"] = name
                if version_number_link := distribution.get("version_number_link"):
                    match = re.search(r'"downloadUrl":\s*"([^"]+)"', version_number_link)
                    if match:
                        contentUrl = match.group(1)
                        if contentUrl:
                            d["contentUrl"] = "https://microbiomedb.org" + contentUrl
                if d:
                    d_list.append(d)
            if d_list:
                output["distribution"] = d_list
            # The first and the latest release of the study.
            if release_dates := sorted(d["datePublished"] for d in d_list if d.get("datePublished")):
                output["datePublished"] = release_dates[0]
                output["dateModified"] = release_dates[-1]

        irt_list = []
        # Associated studies, such as the other HMP phase I subsets. `project` is the
        # site the associated study is on, not a project this study is part of.
        for ad in record["tables"].get("AssociatedDatasets") or []:
            irt = {"@type": "Dataset"}
            if identifier := ad.get("associated_dataset_id"):
                irt["identifier"] = identifier
                irt["url"] = RECORD_URL.format(identifier)
            elif url := ad.get("associated dataset"):
                irt["url"] = url
            if name := ad.get("display_name"):
                irt["name"] = name
            if project := ad.get("project"):
                irt["includedInDataCatalog"] = dict(CATALOGS.get(project, {"@type": "DataCatalog", "name": project}))

            citation = {"@type": "ScholarlyArticle"}
            if cite_pmid := ad.get("pmid"):
                citation["pmid"] = cite_pmid
            if cite_url := ad.get("pubmed_link"):
                citation["url"] = cite_url
            if len(citation) > 1:
                irt["citation"] = citation

            if len(irt) > 1:
                irt_list.append(irt)

        # Links to related studies on other sites: "Study at ClinEpiDB" holds clinical data
        # on the same participants. A link row's dataset_id is this study's own id; the
        # linked study's id is in its URL.
        for link in record["tables"].get("HyperLinks") or []:
            if not (url := link.get("url") or link.get("hyper_link")):
                continue
            irt = {"@type": "Dataset", "url": url}
            if match := re.search(r"/record/dataset/(DS_\w+)", url):
                irt["identifier"] = match.group(1)
            if name := link.get("text"):
                irt["name"] = name
            if "clinepidb.org" in url:
                irt["includedInDataCatalog"] = dict(CATALOGS["ClinEpiDB"])
            irt_list.append(irt)

        if irt_list:
            output["isRelatedTo"] = irt_list

        yield output

    logger.info("Finished Parsing. Total records: %d", count)
