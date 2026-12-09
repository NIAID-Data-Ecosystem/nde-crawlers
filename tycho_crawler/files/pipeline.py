# Define your item pipelines here
#
# Don't forget to add your pipeline to the ITEM_PIPELINES setting
# See: https://docs.scrapy.org/en/latest/topics/item-pipeline.html


# useful for handling different item types with a single interface
# mapping https://docs.google.com/spreadsheets/d/19hQf4sQ6ZLwvt8ADYyvooYrqmQCsxh386kYnycX3xmg/edit#gid=0

import datetime
import json
import logging
from urllib.parse import parse_qs, urlparse

import dateutil
from biothings.utils.dataload import tab2dict

logger = logging.getLogger("nde-logger")


__all__ = [
    "TychoItemProcessorPipeline",
]


class TychoItemProcessorPipeline:

    # map isAbout.value to variableMeasured field
    variable_measured_map = {
        "case": {"@type": "DefinedTerm", "name": "Case", "url": "http://purl.obolibrary.org/obo/NCIT_C49152"},
        "cumulative incidence": {
            "@type": "DefinedTerm",
            "name": "Cumulative incidence",
            "url": "http://purl.obolibrary.org/obo/EPO_0000061",
        },
        "death": {"@type": "DefinedTerm", "name": "Dead", "url": "http://purl.obolibrary.org/obo/NCIT_C28554"},
        "dead": {"@type": "DefinedTerm", "name": "Dead", "url": "http://purl.obolibrary.org/obo/NCIT_C28554"},
        "complete recovery": {
            "@type": "DefinedTerm",
            "name": "Complete recovery",
            "url": "http://purl.obolibrary.org/obo/NCIT_C82467",
        },
    }

    def process_item(self, item: dict, spider):
        metadata = item.get("metadata")
        identifier = metadata["identifier"]["identifier"].split("/")[-1]
        _id = "tycho_" + identifier.casefold()
        if metadata.get("access"):
            if not isinstance(metadata["access"], list):
                metadata["access"] = [metadata["access"]]
            url = metadata["access"][0]["landingPage"]
        else:
            url = "https://www.tycho.pitt.edu/dataset/" + identifier
        output = {
            "@context": "http://schema.org/",
            "@type": "Dataset",
            "_id": _id,
            "identifier": identifier,
            "sameAs": item.get("zenodo_url"),
            "url": url,
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Project Tycho",
                "url": "https://www.tycho.pitt.edu/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "conditionsOfAccess": "Closed",
            "species": {
                "@type": "DefinedTerm",
                "alternateName": [
                    "Human",
                    "Homo sapines",
                    "Home sapiens",
                    "Homo sapeins",
                    "human",
                    "Homo sapience",
                    "Homo sapiense",
                    "Homo sampiens",
                    "Homo spaiens",
                    "Homo sapiens (SIRT6)",
                    "Homo sapien",
                    "Homo sapients",
                    "Homo spiens",
                    "Homo sapiens (PARIS)",
                    "Humo sapiens",
                    "Homo sapian",
                    "Homo sapians",
                    "Homo sapiens Linnaeus, 1758",
                ],
                "classification": "host",
                "commonName": "Human",
                "curatedBy": {
                    "@type": "SoftwareApplication",
                    "name": "Project Tycho",
                    "url": "https://www.tycho.pitt.edu/",
                    "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
                },
                "displayName": "Human | Homo sapiens",
                "identifier": "9606",
                "inDefinedTermSet": "UniProt",
                "isCurated": True,
                "name": "Homo sapiens",
                "originalName": "Homo sapiens",
                "url": "https://www.uniprot.org/taxonomy/9606",
            },
            "topicCategory": [
                {
                    "name": "Public health and epidemiology",
                    "url": "http://edamontology.org/topic_3305",
                    "identifier": "topic_3305",
                    "inDefinedTermSet": "EDAM",
                    "@type": "DefinedTerm",
                },
                {
                    "name": "Infectious disease",
                    "url": "http://edamontology.org/topic_3324",
                    "identifier": "topic_3324",
                    "inDefinedTermSet": "EDAM",
                    "@type": "DefinedTerm",
                },
            ],
        }

        if metadata.get("identifier") and metadata["identifier"].get("identifier"):
            output["identifier"] = metadata["identifier"]["identifier"]
            output["doi"] = output["identifier"]

        if name := metadata.get("title"):
            output["name"] = name

        if description := metadata.get("description"):
            output["description"] = description

        year_interval = None
        if dates := metadata.get("dates"):
            if not isinstance(metadata["dates"], list):
                dates = [metadata["dates"]]
            for date in dates:
                if date.get("date") and date.get("type") and date["type"].get("value"):
                    if date["type"]["value"].casefold() == "available":
                        output["datePublished"] = date["date"]
                    # Year-only interval, used only when isAbout has no gregorian interval
                    elif date["type"]["value"].casefold() == "intervalequals":
                        year_interval = {
                            "@type": "TemporalInterval",
                            "startDate": date["date"].split("-")[0],
                            "endDate": date["date"].split("-")[1],
                        }
                    elif date["type"]["value"].casefold() == "created":
                        output["dateCreated"] = date["date"]

        # storedIn.dates "Created" is the repository's date (2013-11-28); DataCite has the dataset's
        if date_created := item.get("date_created"):
            output["dateCreated"] = date_created

        if stored := metadata.get("storedIn"):
            if dates := stored.get("dates"):
                for date in dates:
                    if date.get("date") and date.get("type") and date["type"].get("value"):
                        if date["type"]["value"].casefold() == "available":
                            output["datePublished"] = date["date"]

            if licenses := stored.get("licenses"):
                if not isinstance(metadata["storedIn"]["licenses"], list):
                    licenses = [metadata["storedIn"]["licenses"]]
                output["license"] = [
                    license["identifier"]["identifier"]
                    for license in licenses
                    if license.get("identifier") and license["identifier"].get("identifier")
                ]
                if len(output["license"]) == 1:
                    output["license"] = output["license"][0]

        s_cov = []
        if s_coverage := metadata.get("spatialCoverage"):
            if not isinstance(metadata["spatialCoverage"], list):
                s_coverage = [metadata["spatialCoverage"]]
            for coverage in s_coverage:
                c = {"@type": "AdministrativeArea", "locationType": "other"}
                if coverage.get("identifier") and coverage["identifier"].get("identifier"):
                    c["identifier"] = coverage["identifier"]["identifier"]
                if coverage.get("name"):
                    c["name"] = coverage["name"]
                s_cov.append(c)
        if s_cov:
            output["spatialCoverage"] = s_cov

        vm = {
            "@type": "DefinedTerm",
            "name": "Count of disease cases",
            "url": "http://purl.obolibrary.org/obo/APOLLO_SV_00000497",
            "curatedBy": {"@type": "SoftwareApplication", "name": "NIAID Data Ecosystem"},
            "isCurated": True,
        }
        vm_set = set()
        vm_set.add(json.dumps(vm, sort_keys=True))
        mt_list = []
        if types := metadata.get("types"):
            if not isinstance(metadata["types"], list):
                types = [metadata["types"]]
            for t in types:
                vm = {"@type": "DefinedTerm"}
                mt = {"@type": "DefinedTerm"}
                if information := t.get("information"):
                    if name := information.get("value"):
                        vm["name"] = name
                    if url := information.get("valueIRI"):
                        vm["identifier"] = url
                    if vm.get("name") or vm.get("identifier"):
                        vm_set.add(json.dumps(vm, sort_keys=True))
                if method := t.get("method"):
                    if name := method.get("value"):
                        if "surveillance" in name.casefold():
                            mt["name"] = "Surveillance"
                            mt["url"] = "http://purl.obolibrary.org/obo/NCIT_C15719"
                        elif "notification" in name.casefold():
                            mt["name"] = "Notification"
                            mt["url"] = "http://purl.obolibrary.org/obo/NCIT_C25297"
                        else:
                            logger.info("Unknown measurement technique type: %s", name)

                        if identifier := method.get("valueIRI"):
                            mt["identifier"] = identifier
                        if mt.get("name") or mt.get("identifier"):
                            mt_list.append(mt)

        if vm_set:
            output["variableMeasured"] = [json.loads(vm) for vm in vm_set]
        if mt_list:
            output["measurementTechnique"] = mt_list

        keywords = []
        if refinement := metadata.get("refinement"):
            keywords.append(refinement)

        if distributions := metadata.get("distributions"):
            d_list = []
            if not isinstance(metadata["distributions"], list):
                distributions = [metadata["distributions"]]

            for distribution in distributions:
                d = {"@type": "DataDownload"}
                if distribution.get("access") and distribution["access"].get("landingPage"):
                    d["contentUrl"] = distribution["access"]["landingPage"]
                if formats := distribution.get("formats"):
                    if len(formats) == 1:
                        d["encodingFormat"] = formats[0]
                    else:
                        d["encodingFormat"] = formats
                # size is in whole megabytes; small files report 0
                if (size := distribution.get("size")) and (distribution.get("unit") or {}).get("value") == "Megabyte":
                    d["contentSize"] = f"{size} MB"
                if d:
                    d_list.append(d)

            if d_list:
                output["distribution"] = d_list

        a_list = []

        if authors := metadata.get("creators"):
            if not isinstance(metadata["creators"], list):
                authors = [metadata["creators"]]
            for author in authors:
                a = {"@type": "Person"}
                if author_id := author.get("identifier"):
                    if author_id.get("identifierSource") and author_id["identifierSource"] == "URL":
                        a["@type"] = "Organization"
                        a["url"] = author_id["identifier"]
                        a["name"] = author.get("name")
                    elif (
                        author_id.get("identifierSource") and "fairsharing" in author_id["identifierSource"].casefold()
                    ):
                        a["identifier"] = "https://orcid.org/" + author_id["identifier"]
                    elif author_id.get("identifier"):
                        a["identifier"] = author_id["identifier"]
                if name := author.get("fullName"):
                    a["name"] = name
                if first_name := author.get("firstName"):
                    a["givenName"] = first_name
                if last_name := author.get("lastName"):
                    a["familyName"] = last_name

                aff_list = []
                if affiliations := author.get("affiliations"):
                    if not isinstance(author["affiliations"], list):
                        affiliations = [author["affiliations"]]
                    for affiliation in affiliations:
                        aff = {"@type": "Organization"}
                        if affiliation.get("name"):
                            aff["name"] = affiliation["name"]
                        if affiliation.get("identifier") and affiliation["identifier"].get("identifier"):
                            aff["url"] = affiliation["identifier"]["identifier"]
                        if aff:
                            aff_list.append(aff)
                if aff_list:
                    a["affiliation"] = aff_list
                if a:
                    a_list.append(a)

        grants = []
        if acknowledges := metadata.get("acknowledges"):
            if not isinstance(metadata["acknowledges"], list):
                acknowledges = [metadata["acknowledges"]]
            award_numbers = item.get("award_numbers") or {}
            # One MonetaryGrant per DATS Grant; awardees are not mapped to author
            for acknowledge in acknowledges:
                grant = {"@type": "MonetaryGrant"}
                if acknowledge.get("name"):
                    grant["name"] = acknowledge["name"]
                if acknowledge.get("identifier") and acknowledge["identifier"].get("identifier"):
                    if acknowledge["identifier"].get("identifierSource") == "URL":
                        grant_url = acknowledge["identifier"]["identifier"]
                        # projectreporter.nih.gov no longer resolves; its aid is the RePORTER appl_id
                        if urlparse(grant_url).hostname == "projectreporter.nih.gov":
                            if aid := parse_qs(urlparse(grant_url).query).get("aid"):
                                grant_url = f"https://reporter.nih.gov/project-details/{aid[0]}"
                        grant["url"] = grant_url
                    else:
                        grant["identifier"] = acknowledge["identifier"]["identifier"]
                # Award number of the DataCite fundingReference whose awardTitle is the grant name
                if "identifier" not in grant and (award_number := award_numbers.get(acknowledge.get("name"))):
                    grant["identifier"] = award_number
                f_list = []
                if funders := acknowledge.get("funders"):
                    if not isinstance(acknowledge["funders"], list):
                        funders = [acknowledge["funders"]]
                    for funder in funders:
                        f = {"@type": "Organization"}
                        if funder.get("identifier") and funder["identifier"].get("identifier"):
                            f["identifier"] = funder["identifier"]["identifier"]
                        if funder.get("name"):
                            f["name"] = funder["name"]
                        if funder.get("abbreviation"):
                            f["alternateName"] = funder["abbreviation"]
                        if f:
                            f_list.append(f)
                if f_list:
                    grant["funder"] = f_list
                # DATS repeats some grants (e.g. KH.20927009)
                if len(grant) > 1 and grant not in grants:
                    grants.append(grant)

            if grants:
                output["funding"] = grants

        if a_list:
            output["author"] = a_list

        is_based_on_list = []
        if relatedIdentifiers := metadata.get("relatedIdentifiers"):
            if not isinstance(metadata["relatedIdentifiers"], list):
                relatedIdentifiers = [metadata["relatedIdentifiers"]]
            for relatedIdentifier in relatedIdentifiers:
                is_based_on = {"@type": "CreativeWork"}
                if relatedIdentifier.get("relationType") and relatedIdentifier["relationType"].get("value"):
                    if relatedIdentifier["relationType"]["value"].casefold() == "isderivedfrom":
                        if relatedIdentifier.get("identifier") and relatedIdentifier["identifier"].get("identifier"):
                            is_based_on["url"] = relatedIdentifier["identifier"]["identifier"]
                            is_based_on_list.append(is_based_on)
        if is_based_on_list:
            output["isBasedOn"] = is_based_on_list

        credit_text = ""
        if acknowledgements := metadata.get("acknowledgements"):
            if not isinstance(metadata["acknowledgements"], list):
                acknowledgements = [metadata["acknowledgements"]]
            for acknowledgement in acknowledgements:
                if acknowledgement.get("name"):
                    credit_text += acknowledgement["name"] + ", "

        if title := metadata.get("title"):
            credit_text += title + "(version 2.0, April 1, 2018): Project Tycho data release, "

        credit_text += "DOI: " + metadata["identifier"]["identifier"]
        output["creditText"] = item.get("credit_text") or credit_text

        ia_list = []
        hc_list = []
        if about := metadata.get("isAbout"):
            if not isinstance(metadata["isAbout"], list):
                about = [metadata["isAbout"]]
            for a in about:
                if a.get("name") and a.get("identifier"):
                    url = a["identifier"]["identifier"]
                    # "NA" is the pathogen name for conditions without one
                    if a["name"] != "NA" and a["name"] not in keywords:
                        keywords.append(a["name"])
                    if "http://purl.bioontology.org/ontology/NCBITAXON" in url:
                        ia = {
                            "@type": "DefinedTerm",
                            "name": a["name"],
                            "url": f"{url.replace('http://purl.bioontology.org/ontology/NCBITAXON/', 'https://www.uniprot.org/taxonomy/')}",
                            "isCurated": True,
                            "curatedBy": {
                                "@type": "SoftwareApplication",
                                "name": "Project Tycho",
                                "url": "https://www.tycho.pitt.edu/",
                                "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
                            },
                            "inDefinedTermSet": "UniProt",
                        }
                        ia_list.append(ia)
                    elif "http://purl.bioontology.org/ontology/SNOMEDCT" in url:
                        d = tab2dict("./healthConditions.csv", cols=(1, 2, 3, 4), key=0, sep=",")
                        hc = {}
                        if hc_info := d.get(url):
                            hc = {
                                "@type": "DefinedTerm",
                                "originalName": hc_info[0],
                                "name": hc_info[1],
                                "url": hc_info[2],
                                "isCurated": True,
                            }
                        else:
                            hc = {
                                "@type": "DefinedTerm",
                                "name": a["name"],
                                "url": url,
                            }
                        hc_list.append(hc)

                if a.get("value") and a.get("valueIRI"):

                    # variable measured
                    if a["value"].casefold() in self.variable_measured_map:
                        vm = self.variable_measured_map[a["value"].casefold()]
                        if output.get("variableMeasured"):
                            output["variableMeasured"].append(vm)
                        else:
                            output["variableMeasured"] = [vm]

                    # spatial coverage
                    if "https://www.iso.org/obp/ui" in a["valueIRI"] and not any(
                        place.get("identifier") == a["valueIRI"] for place in output.get("spatialCoverage", [])
                    ):
                        sp = {
                            "@type": "AdministrativeArea",
                            "identifier": a["valueIRI"],
                            "name": a["value"],
                            "locationType": "other",
                        }
                        if output.get("spatialCoverage"):
                            output["spatialCoverage"].append(sp)
                        else:
                            output["spatialCoverage"] = [sp]

                    # temporal coverage
                    if "http://reference.data.gov.uk/id/gregorian-interval/" in a["valueIRI"]:
                        dates = a["value"]
                        parts = dates.split("-")
                        start_date = "-".join(parts[:3])
                        end_date = "-".join(parts[3:])
                        start_date = dateutil.parser.parse(start_date, ignoretz=True).date()
                        end_date = dateutil.parser.parse(end_date, ignoretz=True).date()
                        tc = {
                            "@type": "TemporalInterval",
                            "startDate": start_date.isoformat(),
                            "endDate": end_date.isoformat(),
                            "duration": f"P{(end_date - start_date).days}D",
                            "name": "count period",
                            "temporalType": "collection",
                        }
                        if output.get("temporalCoverage"):
                            output["temporalCoverage"].append(tc)
                        else:
                            output["temporalCoverage"] = [tc]

        if year_interval and not output.get("temporalCoverage"):
            output["temporalCoverage"] = [year_interval]
        if keywords:
            output["keywords"] = keywords
        if ia_list:
            output["infectiousAgent"] = ia_list
        if hc_list:
            output["healthCondition"] = hc_list

        return output
