from itertools import batched

from config import logger
from hub.dataload.nde import NDESourceUploader
from utils import as_list, iter_ndjson, lookups, nde_upload_wrapper

# The hub's NCBI BioProject records. A record's _id is its accession in lower case.
BIOPROJECT_COLLECTION = "ncbi_bioproject"
BIOPROJECT_CATALOG = "NCBI BioProject"
# Records whose BioProjects are looked up together. An SRA record is 20 KB on average.
BATCH_SIZE = 1_000


def _bioproject_entry(doc):
    """The isBasedOn entry in which an SRA record names its BioProject, or None."""
    for based_on in as_list(doc.get("isBasedOn")):
        if not isinstance(based_on, dict) or not based_on.get("identifier"):
            continue
        catalogs = as_list(based_on.get("includedInDataCatalog"))
        if any(isinstance(catalog, dict) and catalog.get("name") == BIOPROJECT_CATALOG for catalog in catalogs):
            return based_on
    return None


def _text(value):
    return value.strip() if isinstance(value, str) else ""


def name_from_bioproject(docs, find_projects):
    """Give the studies among `docs` that have no name the name and description of their BioProject.

    NCBI lists some studies before it has their study record. Its answer for such a study has the
    runs, but no title and no abstract: 258 DDBJ studies in the crawl of 2026-12-26. A study is
    registered from its BioProject, and the BioProject record on the hub has both.

    `find_projects(ids)` returns the BioProject records with those _ids. Returns how many studies
    had no name, and how many of those were named.
    """
    nameless = [doc for doc in docs if not _text(doc.get("name"))]
    entries = [(doc, entry) for doc in nameless if (entry := _bioproject_entry(doc))]
    if not entries:
        return len(nameless), 0

    projects = {
        project["_id"]: project for project in find_projects([str(e["identifier"]).lower() for _, e in entries])
    }
    named = 0
    for doc, entry in entries:
        project = projects.get(str(entry["identifier"]).lower(), {})
        if not (name := _text(project.get("name"))):
            continue
        doc["name"] = name
        # As in the crawler, where the BioProject entry takes the study's name
        entry["name"] = name
        if not _text(doc.get("description")) and (description := _text(project.get("description"))):
            doc["description"] = description
        named += 1
    return len(nameless), named


class NCBI_SRA_Uploader(NDESourceUploader):
    name = "ncbi_sra"

    @nde_upload_wrapper
    def load_data(self, data_folder):
        loaded = None  # whether the BioProject records are on the hub: asked once, when first needed

        def find_projects(ids):
            nonlocal loaded
            if loaded is None:
                loaded = lookups.ready(BIOPROJECT_COLLECTION, wait=10)
                if not loaded:
                    logger.warning(
                        "NCBI SRA: %s is not loaded, so studies without a title stay unnamed", BIOPROJECT_COLLECTION
                    )
            if not loaded:
                return []
            try:
                return lookups.find_in(BIOPROJECT_COLLECTION, "_id", ids, {"name": 1, "description": 1})
            except RuntimeError as error:
                # The names are an addition: a lookup that cannot be read must not fail the upload
                logger.warning("NCBI SRA: %s; %s studies without a title stay unnamed", error, len(ids))
                return []

        nameless = named = 0
        for batch in batched(iter_ndjson(data_folder), BATCH_SIZE):
            found = name_from_bioproject(batch, find_projects)
            nameless += found[0]
            named += found[1]
            yield from batch
        logger.info("NCBI SRA: %s studies came without a title, %s took the name of their BioProject", nameless, named)
