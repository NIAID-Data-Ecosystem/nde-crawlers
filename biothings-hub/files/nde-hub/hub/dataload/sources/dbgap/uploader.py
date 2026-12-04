import copy

from hub.dataload.nde import NDESourceUploader
from hub.dataload.sources.covid_radx.uploader import HOMO_SAPIENS


class dbGaP_Uploader(NDESourceUploader):
    name = "dbgap"

    def post_process(self, doc):
        """Every dbGaP study is human. Set here rather than in the crawler so the descriptions
        stage, which skips records that have species, still mines infectiousAgent."""
        species = doc.get("species", [])
        if not isinstance(species, list):
            species = [species]
        others = [term for term in species if not (isinstance(term, dict) and term.get("identifier") == "9606")]
        doc["species"] = [copy.deepcopy(HOMO_SAPIENS)] + others
        return doc
