from hub.dataload.nde import NDESourceUploader


class FlowRepositoryUploader(NDESourceUploader):
    name = "flowrepository"
    __metadata__ = {
        "src_meta": {
            "sourceInfo": {
                "description": "FlowRepository is a database of flow cytometry experiments where you can query and download data collected and annotated according to the MIFlowCyt standard. It is primarily used as a data deposition place for experimental findings published in peer-reviewed journals in the flow cytometry field.",
                "identifier": "Flow Repository",
                "name": "Flow Repository",
                "url": "http://flowrepository.org/",
            }
        }
    }
