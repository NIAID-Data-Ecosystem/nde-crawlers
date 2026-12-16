import os

import biothings
import biothings.hub.dataload.uploader as uploader
import timeout_decorator
from hub.dataload.nde import NDESourceUploader
from utils import nde_upload_wrapper

from .parser import parse_files


class Biostudies_Uploader(uploader.ParallelizedSourceUploader):
    name = "biostudies"
    # Merged after OmicsDI: keep OmicsDI's catalog entry and the fields only OmicsDI has.
    __metadata__ = {
        "merger": "merge_struct",
        "merger_kwargs": {"aslistofdict": "includedInDataCatalog", "include": ["includedInDataCatalog"]},
    }
    storage_class = biothings.utils.storage.IgnoreDuplicatedStorage
    keep_archive = 8
    MAX_PARALLEL_UPLOAD = 3

    def jobs(self):
        jobs = []
        # iterate over each directory in the download directory
        for file in os.listdir(self.data_folder):
            accno_file = os.path.join(self.data_folder, file)
            jobs.append((accno_file,))
        return jobs

    @timeout_decorator.timeout(1800, timeout_exception=TimeoutError)
    def parse_files_with_timeout(self, input_file):
        return list(parse_files(input_file))

    # a timed-out job raises, so the upload fails instead of losing the file's studies
    @nde_upload_wrapper
    def load_data(self, input_file):
        yield from self.parse_files_with_timeout(input_file)

    @classmethod
    def get_mapping(cls):
        return NDESourceUploader.get_mapping()
