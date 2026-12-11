from hub.dataload.nde import NDESourceUploader


class Microbiomedb_Uploader(NDESourceUploader):
    name = "microbiomedb"

    __metadata__ = {
        "src_meta": {
            "sourceInfo": {
                "description": "MicrobiomeDB was developed as a discovery tool that empowers researchers to fully leverage their experimental metadata to construct queries that interrogate microbiome datasets.",
                "name": "MicrobiomeDB",
                "identifier": "MicrobiomeDB",
                "url": "https://microbiomedb.org/mbio/app",
            }
        }
    }
