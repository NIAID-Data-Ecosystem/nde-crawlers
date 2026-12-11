import copy

from hub.dataload.nde import NDESourceUploader

HOMO_SAPIENS = {
    "@type": "DefinedTerm",
    "identifier": "9606",
    "inDefinedTermSet": "UniProt",
    "url": "https://www.uniprot.org/taxonomy/9606",
    "originalName": "homo sapiens",
    "isCurated": True,
    "curatedBy": {
        "@type": "SoftwareApplication",
        "name": "PubTator",
        "url": "https://www.ncbi.nlm.nih.gov/research/pubtator/api.html",
        "dateModified": "2023-10-05",
    },
    "name": "Homo sapiens",
    "commonName": "Human",
    "displayName": "Human | Homo sapiens",
    "alternateName": [
        "Human",
        "Homo sapiens Linnaeus, 1758",
        "human",
        "Home sapiens",
        "Homo sampiens",
        "Homo sapeins",
        "Homo sapian",
        "Homo sapians",
        "Homo sapien",
        "Homo sapience",
        "Homo sapiense",
        "Homo sapients",
        "Homo sapines",
        "Homo spaiens",
        "Homo spiens",
        "Humo sapiens",
    ],
    "classification": "host",
}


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
