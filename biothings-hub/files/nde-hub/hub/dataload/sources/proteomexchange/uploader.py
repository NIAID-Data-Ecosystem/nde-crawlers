from hub.dataload.nde import NDESourceUploader


class ProteomeXchangeUploader(NDESourceUploader):
    name = "proteomexchange"
    # Merged after OmicsDI: keep OmicsDI's catalog entry and the fields only OmicsDI has.
    __metadata__ = {
        "merger": "merge_struct",
        "merger_kwargs": {"aslistofdict": "includedInDataCatalog", "include": ["includedInDataCatalog"]},
    }
