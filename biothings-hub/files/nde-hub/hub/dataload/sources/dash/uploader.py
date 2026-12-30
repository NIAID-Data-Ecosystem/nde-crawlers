import copy

from hub.dataload.nde import NDESourceUploader
from hub.dataload.sources.dbgap.uploader import HOMO_SAPIENS


class dashUploader(NDESourceUploader):
    name = "dash"
    __metadata__ = {
        "src_meta": {
            "sourceInfo": {
                "description": "The NICHD Data and Specimen Hub(DASH) is a centralized resource that allows researchers to share and access de-identified data from studies funded by NICHD. DASH also serves as a portal for requesting biospecimens from selected DASH studies. DASH serves as a mechanism for NICHD-funded extramural and intramural investigators to share research data from studies in accordance with NIH Data Sharing Policies. Many of the NICHD-funded research studies also collected biospecimens that are stored in the NICHD Contracted Biorepository. To provide access to these biospecimens, DASH will store and make available to other investigators the biospecimen catalog for studies that have associated research data in DASH. By supporting data and biospecimen access through DASH, NICHD aims to accelerate scientific findings and improve human health.",
                "identifier": "NICHD Data and Specimen Hub (NICHD DASH)",
                "name": "NICHD Data and Specimen Hub (NICHD DASH)",
                "url": "https://dash.nichd.nih.gov/",
            }
        }
    }

    def post_process(self, doc):
        """Every NICHD DASH study is of people or of human specimens: of the 273 on 2026-12-24, 268
        count participants by race, ethnicity or life stage, and the other five are of communities,
        care programs, donor milk and trophoblast cells. Set here rather than in the crawler, as
        for dbGaP, so the descriptions stage, which skips records that have species, still reads
        infectious agents."""
        species = doc.get("species", [])
        if not isinstance(species, list):
            species = [species]
        others = [term for term in species if not (isinstance(term, dict) and term.get("identifier") == "9606")]
        doc["species"] = [copy.deepcopy(HOMO_SAPIENS)] + others
        return doc
