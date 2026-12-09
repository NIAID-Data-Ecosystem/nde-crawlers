# Define your item pipelines here
#
# Don't forget to add your pipeline to the ITEM_PIPELINES setting
# See: https://docs.scrapy.org/en/latest/topics/item-pipeline.html


# useful for handling different item types with a single interface

import datetime
import logging
import math
import re

from w3lib.html import remove_tags

logger = logging.getLogger("nde-logger")


__all__ = [
    "DryadItemProcessorPipeline",
]

# API relatedWorks relationship -> NDE property. primary_article is the JSON-LD citation; other relationships are
# not mapped.
RELATED_WORKS = {
    "software": "isBasedOn",
    "dataset": "isRelatedTo",
}

DOI_URL = re.compile(r"^https?://(dx\.)?doi\.org/", re.IGNORECASE)

# API metrics key -> (InteractionCounter name, Action name, Action url). metrics.citations has no NDE property.
METRICS = {
    "views": ("Views", "View", "https://schema.org/ViewAction"),
    "downloads": ("Downloads", "Download", "https://schema.org/DownloadAction"),
}

# A keyword that is only a year range, e.g. "1996 - 2008": Dryad Classic's temporal coverage field
YEAR_RANGE = re.compile(r"([0-9]{4})\s*[-–/]\s*([0-9]{4})")


def year_intervals(keywords):
    """A TemporalInterval per distinct year-range keyword with start <= end <= the current year."""
    intervals = []
    for keyword in keywords:
        if not isinstance(keyword, str) or not (match := YEAR_RANGE.fullmatch(keyword.strip())):
            continue
        start, end = match.groups()
        if int(start) <= int(end) <= datetime.date.today().year:
            interval = {"@type": "TemporalInterval", "startDate": start, "endDate": end}
            if interval not in intervals:
                intervals.append(interval)
    return intervals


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


class DryadItemProcessorPipeline:
    def format_date(self, date_string):
        """Formats python and military datetime into an isoformat date

        Args:
            date_string: a date string
        Returns: An isoformatted date if there is a datetime if not then return None
        """
        if re.match(r"\d+-\d+-\d+", date_string):
            # Extract just the YYYY-MM-DD portion, handling all variants:
            # "2022-05-23", "2022-05-23T00:00:00Z", "2022-05-23 15:04:04 UTC"
            date_only = date_string.split("T")[0].split()[0]
            return datetime.datetime.fromisoformat(date_only).date().isoformat()
        return None

    def related_work(self, work):
        """The CreativeWork for one API relatedWorks entry, or None without an identifier."""
        identifier = (work.get("identifier") or "").strip()
        if not identifier:
            return None
        entry = {"@type": "CreativeWork"}
        if identifier.startswith("http"):
            entry["url"] = identifier
        if (work.get("identifierType") or "").casefold() == "doi":
            entry["identifier"] = DOI_URL.sub("", identifier)
        elif "url" not in entry:
            entry["identifier"] = identifier
        return entry

    def process_item(self, item: dict, spider):
        last_part = item.pop("@id").split("/")[-1]
        if "dryad." in last_part:
            last_part = last_part.replace("dryad.", "")
        url = item.pop("url")
        output = {
            "@context": item.pop("@context"),
            "@type": item.pop("@type"),
            "url": url,
            "_id": "DRYAD_" + last_part.replace(".", "_"),
            "includedInDataCatalog": {
                "@type": "DataCatalog",
                "name": "Dryad Digital Repository (Dryad)",
                "url": "https://datadryad.org",
                "versionDate": datetime.date.today().isoformat(),
                "archivedAt": url,
            },
        }

        if name := item.pop("name", None):
            output["name"] = name

        if description := item.pop("abstract", None):
            if methods := item.pop("methods", None):
                description = description + "\nMethods\n" + methods
            output["description"] = description

        if has_part := item.pop("usageNotes", None):
            clean_text = remove_tags(has_part).strip()
            output["hasPart"] = {"@type": "CreativeWork", "name": clean_text}

        if identifier := item.pop("identifier", None):
            output["identifier"] = identifier
            if "doi" in identifier:
                output["doi"] = identifier.lstrip("doi:")

        if keywords := item.pop("keywords", None):
            output["keywords"] = keywords
            if temporal_coverage := year_intervals(keywords):
                output["temporalCoverage"] = temporal_coverage

        # we want to convert author.sameAs to author.url. If orcid url then convert to author.identifier
        if authors := item.pop("creator", None):
            author_list = []
            # checks if there is a list of authors
            if not isinstance(authors, list):
                if same_as := authors.pop("sameAs", None):
                    if "orcid" in same_as:
                        authors["identifier"] = same_as
                    else:
                        authors["url"] = same_as
                # Dryad's JSON-LD does not always type its creators, and
                # check_schema rejects an untyped author.
                authors.setdefault("@type", "Person")
                output["author"] = authors
            else:
                for author in authors:
                    if same_as := author.pop("sameAs", None):
                        if "orcid" in same_as:
                            author["identifier"] = same_as
                        else:
                            author["url"] = same_as
                    author.setdefault("@type", "Person")
                    author_list.append(author)
                output["author"] = author_list

        # change distribution
        if distribution := item.pop("distribution", None):
            if distribution.get("hasPart"):
                raise AssertionError("Distribution contains hasPart")
            elif content_url := item.pop("contentUrl", None):
                distribution["hasPart"] = content_url
            else:
                pass
            # storageSize: total bytes of the dataset's files
            if content_size := format_size(item.pop("storageSize", None)):
                distribution["contentSize"] = content_size
            distribution.setdefault("@type", "DataDownload")
            output["distribution"] = distribution

        # API locations: place names and points; bounding boxes have no NDE property
        spatial_coverage = []
        for location in item.pop("locations", None) or []:
            area = {"@type": "AdministrativeArea"}
            if place := location.get("place"):
                area["name"] = place
            point = location.get("point") or {}
            if point.get("latitude") is not None and point.get("longitude") is not None:
                area["geo"] = {
                    "@type": "GeoCoordinates",
                    "latitude": point["latitude"],
                    "longitude": point["longitude"],
                }
            if len(area) > 1:
                spatial_coverage.append(area)
        if spatial_coverage:
            output["spatialCoverage"] = spatial_coverage

        # primary article; its doi feeds the hub's PubMed citations stage
        if citation := item.pop("citation", None):
            if isinstance(citation, str) and (match := DOI_URL.match(citation)):
                output["citation"] = {"@type": "ScholarlyArticle", "doi": citation[match.end() :], "url": citation}
            else:
                output["citation"] = {"@type": "CreativeWork", "url": citation}

        for work in item.pop("relatedWorks", None) or []:
            if (field := RELATED_WORKS.get(work.get("relationship"))) and (entry := self.related_work(work)):
                output.setdefault(field, []).append(entry)

        if license_obj := item.pop("license", None):
            output["license"] = license_obj

        if date_pub := item.pop("publicationDate", None):
            date_pub = datetime.datetime.fromisoformat(date_pub).date().isoformat()
            output["datePublished"] = date_pub

        if date_mod := self.format_date(item.pop("lastModificationDate", None) or ""):
            output["dateModified"] = date_mod

        metrics = item.pop("metrics", None) or {}
        counters = []
        for key, (name, action, action_url) in METRICS.items():
            if count := metrics.get(key):
                counters.append(
                    {
                        "@type": "InteractionCounter",
                        "name": name,
                        "userInteractionCount": count,
                        "interactionType": {"@type": "Action", "name": action, "url": action_url},
                    }
                )
        if counters:
            output["interactionStatistic"] = counters

        if is_accessible := item.pop("isAccessibleForFree", None):
            output["isAccessibleForFree"] = is_accessible

        if coa := item.pop("visibility", None):
            if coa.casefold() == "public":
                output["conditionsOfAccess"] = "Open"
            else:
                output["conditionsOfAccess"] = coa

        if funding := item.pop("funders", None):
            fds = []
            for funder in funding:
                fd = {"@type": "MonetaryGrant"}
                organization = {"@type": "Organization"}
                if name := funder.get("organization"):
                    organization["name"] = name
                # the funder's ROR id or Crossref Funder ID, per identifierType
                if funder_id := funder.get("identifier"):
                    organization["identifier"] = funder_id
                if len(organization) > 1:
                    fd["funder"] = organization
                if (award_uri := funder.get("awardURI")) and award_uri.startswith("http"):
                    fd["url"] = award_uri
                if identifier := funder.get("awardNumber"):
                    fd["identifier"] = identifier
                fds.append(fd)
            output["funding"] = fds

        if coa := item.pop("curationStatus", None):
            if coa.casefold() == "published":
                output["conditionsOfAccess"] = "Open"
            elif coa.casefold() == "embargoed":
                output["conditionsOfAccess"] = "Embargoed"
            else:
                output["conditionsOfAccess"] = "Restricted"
            # public statuses: Published, Embargoed, Retracted
            if coa.casefold() == "retracted":
                output["creativeWorkStatus"] = "Retired"

        # if date_pub := item.pop('datePublished'):
        #     date_pub = datetime.datetime.strptime(date_pub.split(': ')[1], '%B %d, %Y').date().isoformat()
        #     output['datePublished'] = date_pub

        # remove unneeded values
        item.pop("provider", None)
        item.pop("publisher", None)
        item.pop("version", None)
        item.pop("links", None)
        item.pop("identifier", None)
        item.pop("id", None)
        item.pop("storageSize", None)
        item.pop("relatedPublicationISSN", None)
        # made using api
        item.pop("description", None)
        # provided in json+ld as name
        item.pop("title", None)
        # provided in json+ld as creators
        item.pop("authors", None)
        item.pop("versionNumber", None)
        item.pop("versionStatus", None)
        item.pop("versionChanges", None)
        item.pop("sharingLink", None)
        item.pop("userId", None)
        item.pop("changedFields", None)
        item.pop("license", None)
        # JSON-LD copy of API locations
        item.pop("spatialCoverage", None)
        # JSON-LD list of DataCite system dates (created, issued, ...), not coverage
        item.pop("temporalCoverage", None)
        item.pop("_links", None)
        item.pop("fieldOfScience", None)
        item.pop("hsiStatement", None)
        callback_url = item.pop("callback_url", None)

        if item:
            logger.warning("Haven't parsed all keys in dryad_crawler: " + ", ".join(item.keys()))
            logger.warning("Callback URL: %s", callback_url)

        return output
