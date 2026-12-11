# Define your item pipelines here
#
# Don't forget to add your pipeline to the ITEM_PIPELINES setting
# See: https://docs.scrapy.org/en/latest/topics/item-pipeline.html


# useful for handling different item types with a single interface
# mapping https://docs.google.com/spreadsheets/d/19hQf4sQ6ZLwvt8ADYyvooYrqmQCsxh386kYnycX3xmg/edit#gid=0

import datetime
import logging
import re
import string

logger = logging.getLogger("nde-logger")

# Funding placeholders and "no funding" statements, casefolded without surrounding punctuation ("-" becomes "")
NO_FUNDING = {
    "",
    "none",
    "n/a",
    "na",
    "n.a",
    "non",
    "not disclosed",
    "see linked paper",
    "see manuscript",
    "see linked manuscript",
    "see publication",
    "see the publication",
    "as described in the publication",
    "no funding",
    "no specific funding",
    "no funding was used for this project",
}


__all__ = [
    "FlowRepositoryItemProcessorPipeline",
]


class FlowRepositoryItemProcessorPipeline:
    def match(self, authors, author_name, role):
        for author in authors:
            if author["name"] == author_name:
                author.setdefault("role", []).append(role)
                return authors
        authors.append({"@type": "Person", "name": author_name, "role": [role]})

        return authors

    def process_item(self, item: dict, spider):
        # pop the keys that do not contain a list first
        url = item.pop("url")
        updated_at = item.pop("updated_at", None)
        download_url = item.pop("download_url", None)
        journals = item.pop("journals", None) or []
        # convert keys that are not organizations or manuscripts
        for key, value in item.items():
            if key != "Organizations:" and key != "Manuscripts:":
                item[key] = " ".join(value)
            else:
                pass

        identifier = item.pop("Repository ID:")
        # logger.info(f"Url: {url}, ID: {identifier}")
        assert isinstance(item.get("Organizations:"), list)
        assert isinstance(item.get("Manuscripts:"), list)

        output = {
            "@type": "Dataset",
            "url": url,
            "_id": "FLOW_" + identifier,
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Flow Repository",
                "url": "http://flowrepository.org/",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
            "measurementTechnique": {
                "@type": "DefinedTerm",
                "name": "flow cytometry method",
                "url": "http://purl.obolibrary.org/obo/MMO_0000617",
                "inDefinedTermSet": "MMO",
                "curatedBy": {"@type": "SoftwareApplication", "name": "Flow Repository", "url": "http://flowrepository.org/", "dateModified": datetime.date.today().isoformat()},
                "isCurated": True
            },
            "conditionsOfAccess": "Open",
            "license": "http://flowrepository.org/terms_of_service",
            "creditText": (
                "Please reference us by citing: Spidlen J, Breuer K, Rosenberg C, Kotecha N and Brinkman RR. "
                "FlowRepository - A Resource of Annotated Flow Cytometry Datasets Associated with Peer-reviewed "
                "Publications. Cytometry A. 2012 Sep; 81(9):727-31. https://doi.org/10.1002/cyto.a.22106"
            ),
        }
        """ These are the keys:
            ['Repository ID:', 'Experiment name:', 'MIFlowCyt score:', 'Primary researcher:', 'PI/manager:',
            'Uploaded by:', 'Experiment dates:', 'Dataset uploaded:', 'Last updated:', 'Keywords:', 'Manuscripts:',
            'Organizations:', 'Purpose:', 'Conclusion:', 'Comments:', 'Funding:', 'Quality control:']
            Organizations and manuscripts can be more than one.
        """

        output["identifier"] = identifier
        if name := item.pop("Experiment name:", None):
            output["name"] = name

        # get the authors
        authors = []

        if author_name := item.pop("Primary researcher:", None):
            author = {"@type": "Person", "name": author_name, "role": ["Primary researcher"]}
            # if there is a Primary research then attach aff names
            if aff_names := [name for name in item.pop("Organizations:", None) or [] if name != "None"]:
                affiliations = []
                for aff_name in aff_names:
                    affiliation = {"@type": "Organization", "name": aff_name}
                    affiliations.append(affiliation)
                author["affiliation"] = affiliations
            authors.append(author)
        else:
            # No primary researcher so we use author.name
            if author_names := item.pop("Organizations", None):
                for author_name in author_names:
                    author = {"@type": "Person", "name": author_name}
                    authors.append(author)

        if author_name := item.pop("PI/manager:", None):
            authors = self.match(authors, author_name, "PI/manager")

        if author_name := item.pop("Uploaded by:", None):
            authors = self.match(authors, author_name, "Uploader")

        # One role stays a string
        for author in authors:
            if len(author.get("role", [])) == 1:
                author["role"] = author["role"][0]

        if authors:
            output["author"] = authors

        if temp_dates := item.pop("Experiment dates:", None):
            # All dates should be in this date pattern
            if dates := re.findall(r"\d+-\d+-\d+", temp_dates):
                dates = [datetime.datetime.fromisoformat(date_string).date().isoformat() for date_string in dates]
            else:
                logger.error("Could not parse dates. URL: %s", output["url"])
            # First date entry could be start or end date
            date = datetime.datetime.strptime(dates[0], "%Y-%m-%d").date().isoformat()
            assert len(dates) <= 2, f"There are more than 2 dates: {dates}. URL: {output['url']}"
            # check if there is more than one date
            if len(dates) > 1:
                end_date = datetime.datetime.strptime(dates[1], "%Y-%m-%d").date().isoformat()
                output["temporalCoverage"] = {"@type": "TemporalInterval", "temporalType": "study date", "startDate": date, "endDate": end_date}
            elif re.findall(r"\d+-\d+-\d+.*-", temp_dates):
                output["temporalCoverage"] = {"@type": "TemporalInterval", "temporalType": "study date", "startDate": date}
            else:
                output["temporalCoverage"] = {"@type": "TemporalInterval", "temporalType": "study date", "endDate": date}
                # I have not found an example of an end date yet.
                logger.info("There is only end date. URL: %s", output["url"])

        if date_pub := item.pop("Dataset uploaded:", None):
            # Recent uploads show as "Mon DD" or a time ("11:45AM"), which carry no year
            if re.fullmatch(r"[A-Za-z]{3} \d{4}", date_pub):
                output["datePublished"] = datetime.datetime.strptime(date_pub, "%b %Y").strftime("%Y-%m")
            else:
                logger.warning("Date Uploaded has not been parsed. URL: %s", output["url"])

        # dateModified comes from the listing's timestamp
        item.pop("Last updated:", None)
        if updated_at:
            output["dateModified"] = (
                datetime.datetime.fromtimestamp(int(updated_at), datetime.timezone.utc).date().isoformat()
            )

        if download_url:
            output["distribution"] = {
                "@type": "DataDownload",
                "name": "FCS files",
                "contentUrl": download_url,
            }
            if output.get("dateModified"):
                output["distribution"]["dateModified"] = output["dateModified"]

        if keywords := item.pop("Keywords:", None):
            keywords = keywords.strip("[]").split("] [")
            keywords = [keyword for keyword in keywords if keyword.casefold() != "none"]
            if keywords:  # Only add to output if there are valid keywords
                output["keywords"] = keywords

        # split manuscripts into two comma separated strings: pmids and pmcs
        if manuscripts := item.pop("Manuscripts:", None):
            manuscripts = [manuscript.strip("[]") for manuscript in manuscripts]
            pmcs = []
            pmids = []
            for manuscript in manuscripts:
                if "PMC" in manuscript:
                    pmcs.append(manuscript)
                else:
                    pmids.append(manuscript)

            pmcs = ",".join([*set(pmcs)])
            pmids = ",".join([*set(pmids)])

            if pmcs:
                output["pmcs"] = pmcs
            if pmids:
                output["pmids"] = pmids

        # Records with a PMID or PMC id get their citation from PubMed in the hub
        if journals and not output.get("pmids") and not output.get("pmcs"):
            output["citation"] = [{"@type": "ScholarlyArticle", "journalName": journal} for journal in journals]

        # format the description
        description = ""
        # Do not include these in the description
        none_list = ["none", "n/a", "see linked paper", "not disclosed"]
        if purpose := item.pop("Purpose:", None):
            if purpose.casefold() not in none_list:
                description = description + purpose

        if conclusion := item.pop("Conclusion:", None):
            if conclusion.casefold() not in none_list:
                description = description + "\nConclusion: \n" + conclusion

        if notes := item.pop("Comments:", None):
            if notes.casefold() not in none_list:
                description = description + "\n Notes: \n" + notes

        if qc := item.pop("Quality control:", None):
            if qc.casefold() not in none_list:
                description = description + " " + qc

        if description:
            output["description"] = description

        # TODO Funding is under one string and there's no clear delimiter. We will keep it as if its only one funder for now.
        if funding := item.pop("Funding:", None):
            if funding.strip(string.punctuation + string.whitespace).casefold() not in NO_FUNDING:
                output["funding"] = {"@type": "MonetaryGrant", "description": funding}

        # A percentage, e.g. "100.00%"
        if score := re.fullmatch(r"(\d+(?:\.\d+)?)%", item.pop("MIFlowCyt score:", "")):
            output["aggregateRating"] = {
                "@type": "AggregateRating",
                "ratingValue": float(score.group(1)),
                "bestRating": 100,
                "worstRating": 0,
                "reviewAspect": "MIFlowCyt score",
            }

        if item:
            logger.warning("Haven't parsed all keys in flowrepo_crawler: " + ", ".join(item.keys()))
            logger.warning("Callback URL: %s", output.get("url"))

        return output
