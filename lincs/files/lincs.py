import datetime
import logging
import math

import requests

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s",
    level=logging.INFO,
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("nde-logger")


def format_size(size_bytes):
    """A byte count as text with a decimal unit, e.g. 1754012023 -> "1.75 GB"; None unless a positive number."""
    try:
        size = float(size_bytes)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(size) or size <= 0:
        return None
    for unit in ("bytes", "KB", "MB", "GB", "TB", "PB"):
        if size < 1000 or unit == "PB":
            break
        size /= 1000
    if unit == "bytes":
        return f"{int(size)} bytes"
    return f"{size:.2f}".rstrip("0").rstrip(".") + f" {unit}"


class LINCS:
    def parse_authors(self, authors_string):
        # If there is only one author
        if "," not in authors_string:
            # Check for initials without periods and add periods if needed
            authors_string = " ".join([name + "." if len(name) == 1 else name for name in authors_string.split()])
            return [authors_string]
        else:
            # Handle multiple authors, first replace semicolons with commas if needed
            if ";" in authors_string:
                authors_string = authors_string.replace(";", ",")
            potential_authors = authors_string.split(",")
            authors = []
            i = 0
            while i < len(potential_authors):
                potential_author = potential_authors[i].strip()
                if " " in potential_author or i + 1 == len(potential_authors):
                    authors.append(potential_author)
                else:
                    author = potential_author + ", " + potential_authors[i + 1].strip()
                    authors.append(author)
                    i += 1
                i += 1
            authors = [
                " ".join([name + "." if len(name) == 1 else name for name in author.split()]) for author in authors
            ]
            return list(set(authors))

    def parser(self):
        lincsportal_url = "https://lincsportal.ccs.miami.edu/dcic/api/fetchdata?limit=1000&searchTerm=*"
        lincsportal_res = requests.get(lincsportal_url, verify=False)
        logger.info(f"Started extraction of LINCS database: {lincsportal_url}.")
        logger.info(f"Request status: {lincsportal_res.status_code}")
        lincsportal_data = lincsportal_res.json()

        docs = []  # Collect all processed documents here

        for document in lincsportal_data["results"]["documents"]:
            document["@type"] = "Dataset"
            document["includedInDataCatalog"] = {
                "name": "Library of Integrated Network-based Cellular Signatures (LINCS)",
                "url": "https://lincsportal.ccs.miami.edu/datasets/",
                "@type": "DataCatalog",
                "versionDate": datetime.datetime.today().strftime("%Y-%m-%d"),
            }
            url = f'https://lincsportal.ccs.miami.edu/datasets/view/{document["datasetid"]}'
            document["url"] = url
            document["includedInDataCatalog"]["archivedAt"] = url
            # LDP data packages download without login.
            document["conditionsOfAccess"] = "Open"
            document["isAccessibleForFree"] = True

            if "assayoverview" in document:
                document["description"] = document.pop("assayoverview")

            author_list = []
            if "centerurl" in document:
                if "principalinvestigator" in document:
                    authors = self.parse_authors(document["principalinvestigator"])
                    for author in authors:
                        affiliation = {"@type": "Organization", "name": document["centerfullname"]}
                        if document["centerurl"]:
                            affiliation["url"] = document["centerurl"]
                        author_list.append(
                            {
                                "@type": "Person",
                                "name": author,
                                "affiliation": affiliation,
                            }
                        )
                document.pop("principalinvestigator")
                document.pop("centerurl")
                document.pop("centerfullname")

            if "funding" in document:
                # One string may hold several grants: "NIH 1U54HG006097-01; NIH 1U54HL127365-01".
                funding = document.pop("funding")
                if isinstance(funding, str):
                    funding = funding.split(";")
                grants = [{"@type": "MonetaryGrant", "identifier": grant.strip()} for grant in funding if grant.strip()]
                if grants:
                    document["funding"] = grants if len(grants) > 1 else grants[0]

            if "publication" in document:
                publication = document.pop("publication")
                if isinstance(publication, list):
                    publication = ",".join(str(pmid) for pmid in publication)
                if publication:
                    document["pmids"] = str(publication)

            if "datemodified" in document:
                try:
                    date = datetime.datetime.strptime(document["datemodified"], "%Y-%m-%d")
                    document["dateModified"] = date.strftime("%Y-%m-%d")
                except ValueError:
                    logger.warning("Invalid date format in datemodified: " + document["datemodified"])
                document.pop("datemodified")

            if "screeninglabinvestigator" in document:
                authors = self.parse_authors(document["screeninglabinvestigator"])
                for author in authors:
                    author_list.append({"@type": "Person", "name": author})
                document.pop("screeninglabinvestigator")

            # Remove duplicate authors
            no_dupes = []
            name_dict = {}
            for author_obj in author_list:
                if author_obj["name"] not in name_dict:
                    no_dupes.append(author_obj)
                    name_dict[author_obj["name"]] = author_obj
            document["author"] = no_dupes

            if "datasetname" in document:
                document["name"] = document.pop("datasetname")

            if "datasetid" in document:
                document["identifier"] = document.pop("datasetid")
                document["_id"] = document["identifier"]

            if "datereleased" in document:
                try:
                    date = datetime.datetime.strptime(document["datereleased"], "%Y-%m-%d")
                    document["datePublished"] = date.strftime("%Y-%m-%d")
                except ValueError:
                    logger.warning("Invalid date format in datereleased: " + document["datereleased"])
                document.pop("datereleased")

            if "assayname" in document:
                assay_data = document.pop("assayname")
                if isinstance(assay_data, str):
                    assay_data = [name.strip() for name in assay_data.split(",")]
                else:
                    assay_data = [name.strip() for name in assay_data]
                unique_assays = list(dict.fromkeys(assay_data))
                document["measurementTechnique"] = [{"@type": "DefinedTerm", "name": assay} for assay in unique_assays]

            # Assay format: "Biochemical" or "Cell based".
            if assay_format := document.pop("assayformat", None):
                techniques = document.setdefault("measurementTechnique", [])
                if assay_format not in [technique["name"] for technique in techniques]:
                    techniques.append({"@type": "DefinedTerm", "name": assay_format})

            if "size" in document:
                # One byte count per data-level package.
                sizes = document.pop("size")
                if isinstance(sizes, str):
                    sizes = [sizes]
                distribution = []
                for size in dict.fromkeys(sizes):
                    if content_size := format_size(size):
                        distribution.append({"@type": "DataDownload", "contentSize": content_size})
                if distribution:
                    document["distribution"] = distribution if len(distribution) > 1 else distribution[0]

            if "physicaldetection" in document:
                document["variableMeasured"] = {"@type": "DefinedTerm", "name": document.pop("physicaldetection")}

            keywords_set = set()
            if "assaydesignmethod" in document:
                method = document.pop("assaydesignmethod")
                if isinstance(method, str):
                    keywords_set.update([k.strip() for k in method.split(",")])
                else:
                    keywords_set.update(method)
            if "biologicalprocess" in document:
                process = document.pop("biologicalprocess")
                if isinstance(process, str):
                    keywords_set.update([k.strip() for k in process.split(",")])
                else:
                    keywords_set.update(process)
            if "technologies" in document:
                keywords_set.add(document.pop("technologies"))
            if "biologicalbucket" in document:
                keywords_set.add(document.pop("biologicalbucket"))
            if "endpointcategorization" in document:
                keywords_set.add(document.pop("endpointcategorization"))
            if "protein" in document:
                for x in document["protein"]:
                    keywords_set.add(x)
                document.pop("protein")
            if "cellline" in document:
                for x in document["cellline"]:
                    keywords_set.add(x)
                document.pop("cellline")
            if keywords_set:
                document["keywords"] = list(keywords_set)

            # Leave isBasedOn and other fields unchanged...
            if "tool" in document and "toollink" in document:
                isBasedOn_list = []
                for index, tool in enumerate(document["tool"]):
                    isBasedOn_list.append({"@type": "CreativeWork", "name": tool, "url": document["toollink"][index]})
                document["isBasedOn"] = isBasedOn_list
                document.pop("tool")
                document.pop("toollink")
            if "protocol" in document:
                protocols = document.pop("protocol")
                # Some values list several URLs separated by "; ".
                if isinstance(protocols, str):
                    protocols = protocols.split("; ")
                for protocol in protocols:
                    if protocol.strip():
                        document.setdefault("isBasedOn", []).append(
                            {"@type": "CreativeWork", "url": protocol.strip(), "name": "protocol"}
                        )

            # Only change isRelatedTo: initially set it based on datasetgroup, then update later.
            # Some EDS datasets list themselves as their group.
            if (rt_id := document.pop("datasetgroup", None)) and rt_id != document.get("identifier"):
                document["isRelatedTo"] = {
                    "@type": "CreativeWork",
                    "_id": rt_id.lower(),
                    "identifier": rt_id,
                    "name": rt_id,  # temporary; will be updated below
                    "url": f"https://lincsportal.ccs.miami.edu/datasets/view/{rt_id}",
                }

            # Remove unused fields
            for key in [
                "concentrations",
                "timepoints",
                "expentimentalcomments",
                "centerletter",
                "id",
                "path",
                "centername",
                "versions",
                "latestversions",
                "datalevels",
                "projectname",
                "ldplink",
                "statsvalues",
                "statsfields",
                "counts",
                "levelspath",
                "datasetlevels",
                "_version_",
                "endpoints",
                "smlincsidentifier",
                "pipeline",
                "phosphoprotein",
                "dockerized_container",
                "iPSC",
                "primarycell",
                "differentiatediPSC",
                "antibody",
                "centerdatasetid",
            ]:
                document.pop(key, None)

            docs.append(document)

        # Build mapping from dataset identifier to proper dataset name.
        mapping = {doc["identifier"]: doc.get("name", doc["identifier"]) for doc in docs}

        # Update isRelatedTo field using the mapping.
        for doc in docs:
            if "isRelatedTo" in doc:
                rt_id = doc["isRelatedTo"]["identifier"]
                proper_name = mapping.get(rt_id, rt_id)
                doc["isRelatedTo"]["name"] = proper_name

        for doc in docs:
            yield doc
