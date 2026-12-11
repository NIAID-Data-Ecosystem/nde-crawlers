from hub.dataload.nde import NDECombinedUploader


# parse() yields Dataset records and the Sample records of their SDRF, so the mapping covers both.
class ProteomeXchangeUploader(NDECombinedUploader):
    name = "proteomexchange"
    # Merged after OmicsDI: keep OmicsDI's catalog entry and the fields only OmicsDI has.
    __metadata__ = {
        "merger": "merge_struct",
        "merger_kwargs": {"aslistofdict": "includedInDataCatalog", "include": ["includedInDataCatalog"]},
    }
