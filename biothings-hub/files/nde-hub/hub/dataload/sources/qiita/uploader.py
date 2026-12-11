import re

from hub.dataload.nde import NDESourceUploader
from utils import as_list, iter_ndjson, lookups, nde_upload_wrapper

# An INSDC study accession (ENA ERP, SRA SRP, DDBJ DRP): the SRA crawler's records are ncbi_sra_<accession>.
SRA_STUDY = re.compile(r"[EDS]RP\d+")
SRA_COLLECTION = "ncbi_sra"
BIOPROJECT_CATALOG = "NCBI BioProject"


def _sra_ids(identifiers):
    """The _ids of the SRA records of the study accessions among `identifiers`."""
    return [f"ncbi_sra_{value.lower()}" for value in map(str, identifiers) if SRA_STUDY.fullmatch(value)]


def _bioprojects(sra_ids):
    """{SRA record _id: the BioProject accessions that the record names in isBasedOn}"""
    if not lookups.ready(SRA_COLLECTION, wait=10):
        raise RuntimeError(f"Lookup collection {SRA_COLLECTION} is not loaded; dump and upload the ncbi_sra source")
    bioprojects = {}
    for sra_doc in lookups.find_in(SRA_COLLECTION, "_id", sra_ids, {"isBasedOn": 1}):
        for based_on in as_list(sra_doc.get("isBasedOn")):
            if not isinstance(based_on, dict) or not based_on.get("identifier"):
                continue
            catalogs = as_list(based_on.get("includedInDataCatalog"))
            if any(isinstance(c, dict) and c.get("name") == BIOPROJECT_CATALOG for c in catalogs):
                bioprojects.setdefault(sra_doc["_id"], []).append(based_on["identifier"])
    return bioprojects


# Example __metadata__ dictionary:
# <SOURCE_NAME> = https://api.data.niaid.nih.gov/v1/metadata
# __metadata__ = {
# "src_meta": {
# 'description': 'A short description of what the source offers, usually found on the source's about page',
# 'name': 'The full source name, Ex. Mendeley Data (not mendeley)',
# 'identifier':'includedInDataCatalog.name value',
# 'schema': 'A dict where the key is the source's metadata variable and the value is our transformation. Ex: {"summary":"description"},
# 'url': 'The source's URL homepage',
# }
# }


class Qiita_Uploader(NDESourceUploader):
    name = "qiita"
    __metadata__ = {
        "src_meta": {
            "sourceInfo": {
                "description": "Qiita(canonically pronounced cheetah) is an entirely open-source microbial study management platform. It allows users to keep track of multiple studies with multiple 'omics data. Additionally, Qiita is capable of supporting multiple analytical pipelines through a 3rd-party plugin system, allowing the user to have a single entry point for all of their analyses. Qiita provides database and compute resources to the global community, alleviating the technical burdens that are typically limiting for researchers studying microbial ecology(e.g. familiarity with the command line or access to compute power).Qiita's platform allows for quick reanalysis of the datasets that have been deposited using the latest analytical technologies. This means that Qiita's internal datasets are living data that is periodically re-annotated according to current best practices.",
                "identifier": "Qiita",
                "name": "Qiita",
                "url": "https://qiita.ucsd.edu/",
            }
        }
    }

    @nde_upload_wrapper
    def load_data(self, data_folder):
        # A Qiita study submitted to EBI is also an NCBI BioProject record. The BioProject accession that the SRA
        # record of its EBI study names lets the build merge the two (post_merge in hub/databuild/builder.py).
        docs = list(iter_ndjson(data_folder))
        bioprojects = _bioprojects([sra_id for doc in docs for sra_id in _sra_ids(as_list(doc.get("identifier")))])
        for doc in docs:
            identifiers = as_list(doc.get("identifier"))
            found = [bioproject for sra_id in _sra_ids(identifiers) for bioproject in bioprojects.get(sra_id, [])]
            if new := [bioproject for bioproject in dict.fromkeys(found) if bioproject not in identifiers]:
                doc["identifier"] = identifiers + new
            yield doc
