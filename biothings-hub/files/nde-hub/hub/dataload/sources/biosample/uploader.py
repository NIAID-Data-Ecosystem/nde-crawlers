from itertools import batched

from config import logger
from hub.dataload.nde import NDESourceSampleUploader
from utils import iter_ndjson, nde_upload_wrapper

from .parser import apply_sex_mapping, file_infectious_agents, load_sex_mapping

# Records whose taxa are looked up together.
TAXA_BATCH_SIZE = 10_000


class BiosampleUploader(NDESourceSampleUploader):
    name = "biosample"

    _sex_mapping = None

    @nde_upload_wrapper
    def load_data(self, data_folder):
        moved = 0
        for batch in batched(iter_ndjson(data_folder), TAXA_BATCH_SIZE):
            moved += file_infectious_agents(batch)
            yield from batch
        logger.info("BioSample: %s species entries filed as infectiousAgent", moved)

    def post_process(self, doc):
        """Map the sample's reported sex onto our controlled vocabulary."""
        if self._sex_mapping is None:
            self._sex_mapping = load_sex_mapping()
        return apply_sex_mapping(doc, self._sex_mapping)
