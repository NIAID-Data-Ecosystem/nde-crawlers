import re

from hub.dataload.nde import NDESourceUploader
from utils import as_list, iter_ndjson, lookups, nde_upload_wrapper
from utils.clinical_trials import load_ct_wrapper
from utils.combine import combine_fields

RADX_COLLECTION = "covid_radx"
# The RADx Data Hub's records are keyed by their dbGaP study accession.
DBGAP_STUDY = re.compile(r"phs\d+", re.I)


class VivliUploader(NDESourceUploader):
    name = "vivli"
    __metadata__ = {
        "src_meta": {
            "url": "https://search.vivli.org/",
            "license_url": "https://vivli.org/resources/vivli-data-use-agreement/",
        }
    }

    @nde_upload_wrapper
    @load_ct_wrapper
    def load_data(self, data_folder):
        yield from iter_ndjson(data_folder)

    def post_process(self, doc):
        # The build merges RADx's record of a study into Vivli's, whose fields win, so RADx's investigators and
        # grants are added here. post_process runs after the funding stage, which RADx's grants have been through.
        radx_ids = [str(value).lower() for value in as_list(doc.get("identifier")) if DBGAP_STUDY.fullmatch(str(value))]
        if radx_ids:
            if not lookups.ready(RADX_COLLECTION, wait=10):
                raise RuntimeError(
                    f"Lookup collection {RADX_COLLECTION} is not loaded; dump and upload the covid_radx source"
                )
            for radx_doc in lookups.find_in(RADX_COLLECTION, "_id", radx_ids, {"author": 1, "funding": 1}):
                combine_fields(doc, radx_doc, ("author", "funding"))
        return doc
