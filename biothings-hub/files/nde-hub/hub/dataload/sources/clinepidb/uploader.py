import copy

from hub.dataload.nde import NDESourceUploader
from hub.dataload.sources.dbgap.uploader import HOMO_SAPIENS
from utils.csv_helper import get_source_data


class ClinEpiDB_Uploader(NDESourceUploader):
    name = "clinepidb"
    __metadata__ = {
        "src_meta": {
            "sourceInfo": {
                "description": "ClinEpiDB, launched in February 2018, is an open-access exploratory data analysis platform. We integrate data from high quality epidemiological studies, and offer tools and visualizations to explore the data within the browser in a point and click interface. We enable investigators to maximize the utility and reach of their data and to make optimal use of data released by others. ClinEpiDB is led by a team of scientists and developers based at the University of Pennsylvania, the University of Georgia, Imperial College London, and several other academic institutions. Currently, we are funded by the Bill and Melinda Gates Foundation for resource development and data integration, and by NIAID for integration of data from the International Centers of Excellence in Malaria Research (ICEMR).",
                "identifier": "Clinical Epidemiology Database (ClinEpiDB)",
                "name": "Clinical Epidemiology Database (ClinEpiDB)",
                "schema": get_source_data(name),
                "url": "https://clinepidb.org/ce/app",
            }
        }
    }

    def post_process(self, doc):
        """Every ClinEpiDB study has human participants. Set after the stages, as for dbGaP, so the
        descriptions stage, which skips records that have species, still mines infectiousAgent."""
        species = doc.get("species", [])
        if not isinstance(species, list):
            species = [species]
        others = [term for term in species if not (isinstance(term, dict) and term.get("identifier") == "9606")]
        doc["species"] = [copy.deepcopy(HOMO_SAPIENS)] + others
        return doc
