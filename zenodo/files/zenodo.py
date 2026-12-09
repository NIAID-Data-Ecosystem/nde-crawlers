"""Standalone Zenodo parser that reads the full XML export tarball.
to query one document: https://zenodo.org/oai2d?verb=GetRecord&identifier=oai:zenodo.org:5680920&metadataPrefix=oai_datacite
to query all documents: https://zenodo.org/oai2d?verb=ListRecords&metadataPrefix=oai_datacite

Instead of harvesting OAI-PMH with sickle, this streams Zenodo's bulk export
(https://zenodo.org/api/exporter/records-xml.tar.gz). Each member is one
<oai_datacite> file whose <payload><resource> block is DataCite kernel-4 XML.
We transform each record into the NDE schema and yield it.

Header fields that the OAI feed would have carried are recovered from the XML:`
  * record id  -> the member filename (e.g. 8435696.xml -> 8435696)
  * dateModified -> DataCite <date dateType="Updated"> (falls back to "Issued")
"""

import datetime
import itertools
import logging
import os
import re
import tarfile
import xml.etree.ElementTree as ET

import dateutil.parser
import requests

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

TARBALL_URL = "https://zenodo.org/api/exporter/records-xml.tar.gz"

# The export holds roughly six million records, so a handful of malformed ones
# is upstream noise; more than this means the transform itself is broken.
MAX_FAILED_RECORDS = 1000

# DataCite kernel-4 namespace, used as an ElementTree tag prefix.
NS = "{http://datacite.org/schema/kernel-4}"

# DataCite relationType -> NDE field
RELATIONS = {
    "IsCitedBy": "citedBy",
    "IsSupplementTo": "citation",
    "IsDescribedBy": "citation",
    "IsDocumentedBy": "citation",
    "IsDerivedFrom": "isBasedOn",
    "IsCompiledBy": "isBasedOn",
    "IsSourceOf": "isBasisFor",
    "HasPart": "hasPart",
}
# resourceTypeGeneral values of Zenodo's publication resource types
PUBLICATION_TYPES = {
    "Book",
    "BookChapter",
    "ConferencePaper",
    "ConferenceProceeding",
    "Dissertation",
    "JournalArticle",
    "Preprint",
    "Report",
    "Standard",
    "Text",
}
# Fields whose index mapping has `doi`; the others take a DOI as `identifier`.
DOI_FIELDS = {"citation", "citedBy", "isBasedOn"}
DOI_PREFIX = re.compile(r"^(?:doi:\s*|https?://(?:dx\.)?doi\.org/)", re.IGNORECASE)
ISO_DATE = re.compile(r"(\d{4})(?:-(\d{2})(?:-(\d{2})(?:T\S*)?)?)?")
# dateutil defaults that differ in year, month and day
DATE_DEFAULTS = (datetime.datetime(2000, 1, 1), datetime.datetime(2001, 2, 2))


# schema.org types for (resourceTypeGeneral, resourceType) pairs. Built at runtime from Zenodo's resource type vocabulary.
def _build_type_mapping():
    mapping = {}
    request = requests.get("https://zenodo.org/api/vocabularies/resourcetypes?page=1").json()
    total = request["hits"]["total"]
    for page in range(1, (total // 100) + 2):
        request = requests.get(f"https://zenodo.org/api/vocabularies/resourcetypes?page={page}&size=100").json()
        for hit in request["hits"]["hits"]:
            prop = hit["props"]
            general = (prop["datacite_general"] or "").lower().replace(" ", "")
            specific = (prop["datacite_type"] or "").lower().replace(" ", "")
            mapping[(general, specific)] = prop["schema.org"].split("/")[-1]
    return mapping


def _find_date(root, *date_types):
    """Return the first <date> element matching the given dateTypes, else the
    first <date>. Uses explicit None checks: an Element with no children is
    falsy, so `find(...) or find(...)` would skip a real match."""
    for date_type in date_types:
        el = root.find(f".//{NS}date[@dateType='{date_type}']")
        if el is not None:
            return el
    return root.find(f".//{NS}date")


def _parse_date(text):
    """Return the date as YYYY-MM-DD, YYYY-MM or YYYY, at the precision given, else None.

    A range ("a/b") gives its start.
    """
    for value in (text, text.split("/")[0].replace(" ", "").replace("_", "-")):
        if iso_date := _iso_date(value):
            return iso_date
        # A part missing from `value` comes out different under the two defaults.
        try:
            first = dateutil.parser.parse(value, ignoretz=True, default=DATE_DEFAULTS[0]).date()
            second = dateutil.parser.parse(value, ignoretz=True, default=DATE_DEFAULTS[1]).date()
        except (dateutil.parser.ParserError, ValueError, OverflowError):
            continue
        if first.year != second.year:
            continue
        if first.month != second.month:
            return f"{first.year:04d}"
        if first.day != second.day:
            return f"{first.year:04d}-{first.month:02d}"
        return first.isoformat()
    return None


def _date_modified(root):
    """Return the date from DataCite <dates>, preferring Updated."""
    el = _find_date(root, "Updated", "Issued")
    if el is None or not el.text:
        return None
    return _parse_date(el.text)


def _date_published(root):
    """Return the Issued date (else the first date)."""
    el = _find_date(root, "Issued")
    if el is None or not el.text:
        return None
    if date_published := _parse_date(el.text):
        return date_published
    logger.info("Could not parse date: %s", el.text)
    return None


def _iso_date(value):
    """Return an ISO date at its own precision (YYYY, YYYY-MM or YYYY-MM-DD), else None."""
    match = ISO_DATE.fullmatch(value.strip())
    if not match:
        return None
    year, month, day = match.groups()
    try:
        # validation only
        datetime.date(int(year), int(month or 1), int(day or 1))
    except ValueError:
        return None
    return "-".join(part for part in (year, month, day) if part)


def _temporal_coverage(root):
    """Return TemporalIntervals from Collected dates and ranges and from Valid ranges (EDTF)."""
    intervals = []
    for el in root.findall(f".//{NS}dates/{NS}date"):
        date_type = el.get("dateType")
        if date_type not in ("Collected", "Valid") or not el.text:
            continue
        start, sep, end = el.text.partition("/")
        # a single Valid date is often the publication or validation date
        if date_type == "Valid" and not sep:
            continue
        interval = {"@type": "TemporalInterval"}
        if start_date := _iso_date(start):
            interval["startDate"] = start_date
        if end_date := _iso_date(end if sep else start):
            interval["endDate"] = end_date
        if len(interval) == 1:
            continue
        if date_type == "Collected":
            interval["temporalType"] = "collection"
        intervals.append(interval)
    return intervals


def _spatial_coverage(root):
    """Return AdministrativeAreas from geoLocationPlace and geoLocationPoint."""
    places = []
    for location in root.findall(f".//{NS}geoLocation"):
        place = {"@type": "AdministrativeArea"}
        name = location.findtext(f"./{NS}geoLocationPlace")
        if name and name.strip():
            place["name"] = name.strip()
        point = location.find(f"./{NS}geoLocationPoint")
        if point is not None:
            try:
                latitude = float(point.findtext(f"./{NS}pointLatitude"))
                longitude = float(point.findtext(f"./{NS}pointLongitude"))
            except (TypeError, ValueError):
                latitude = longitude = None
            if latitude is not None and -90 <= latitude <= 90 and -180 <= longitude <= 180:
                place["geo"] = {"@type": "GeoCoordinates", "latitude": latitude, "longitude": longitude}
        if len(place) > 1:
            places.append(place)
    return places


def _is_publication(general, id_type, value):
    """True for a work typed as a publication, or an untyped non-Zenodo DOI, PMID or arXiv id."""
    if general:
        return general in PUBLICATION_TYPES
    if id_type == "DOI":
        return not DOI_PREFIX.sub("", value).lower().startswith("10.5281/zenodo.")
    return id_type in ("PMID", "arXiv")


def _related_work(id_type, value, field, work_type):
    """Return the object for one relatedIdentifier, or None for an identifier type not handled."""
    work = {"@type": work_type}
    if id_type == "URL":
        work["url"] = value
    elif id_type == "DOI":
        doi = DOI_PREFIX.sub("", value)
        work["doi" if field in DOI_FIELDS else "identifier"] = doi
        work["url"] = "https://doi.org/" + doi
    elif id_type == "PMID" and value.isdigit():
        work["pmid"] = value
        work["url"] = f"https://pubmed.ncbi.nlm.nih.gov/{value}/"
    elif id_type == "arXiv":
        arxiv_id = value.removeprefix("arXiv:")
        work["identifier"] = "arXiv:" + arxiv_id
        work["url"] = "https://arxiv.org/abs/" + arxiv_id
    else:
        return None
    return work


def _funder_identifier(el):
    """Return a ROR id as its URL, a Crossref Funder ID without its 10.13039/ prefix, else the value as given.

    None if empty. CrossRef's funders API gives the unprefixed form, which the hub's funding stage writes.
    """
    value = (el.text or "").strip().rstrip("/")
    if not value:
        return None
    if (el.get("funderIdentifierType") or "").upper() == "ROR" or "ror.org/" in value:
        return "https://ror.org/" + value.rsplit("/", 1)[-1]
    if "10.13039/" in value:
        return value.rsplit("10.13039/", 1)[-1]
    return value


def _apply_version(output, root, url):
    """If the record IsVersionOf a Zenodo DOI, point the doc at the concept (original) version."""
    version_ids = []
    for rel in root.findall(f".//{NS}relatedIdentifier"):
        # A valid version identifier carries only relatedIdentifierType and
        # relationType; any extra attribute (e.g. resourceTypeGeneral) marks a
        # malformed entry whose text is not a clean DOI, so skip it.
        if set(rel.attrib) != {"relatedIdentifierType", "relationType"}:
            continue
        if (
            rel.get("relatedIdentifierType") == "DOI"
            and rel.get("relationType") == "IsVersionOf"
            and rel.text
            and "zenodo" in rel.text
        ):
            # Everything below reads the trailing segment as the concept id, to
            # order the versions and to build `_id` and `url`. Records staged
            # for archiving carry a placeholder there instead of a number
            # ("10.5281/zenodo.TO_BE_FILLED_AFTER_ZENODO_ARCHIVE"), which yields
            # no usable id, so they are left on the record's own version.
            if not rel.text.rsplit(".", 1)[-1].isdigit():
                logger.warning("Ignoring version DOI without a numeric concept id: %s (%s)", rel.text, url)
                continue
            version_ids.append(rel.text)

    if not version_ids:
        return

    version_ids = list(set(version_ids))
    if len(version_ids) > 1:
        version_ids = [min(version_ids, key=lambda doi: int(doi.split(".")[-1]))]

    version_id = version_ids[0]
    concept_num = version_id.rsplit(".", 1)[-1]
    output["versionId"] = version_id
    output["sameAs"] = [url]
    output["doi"] = version_id
    output["identifier"] = version_id.rsplit("/", 1)[-1]
    output["_id"] = "ZENODO_" + concept_num
    output["url"] = "https://zenodo.org/record/" + concept_num


def build_doc(content, record_id, types, missing_types):
    """Transform one tarball member (raw XML bytes) into an NDE doc, or None.

    Returns None when no @type can be assigned (every doc must have a type).
    """
    root = ET.fromstring(content)

    url = "https://zenodo.org/records/" + record_id
    date_modified = _date_modified(root)

    output = {
        "@context": "https://schema.org/",
        "includedInDataCatalog": {
            "@type": "DataCatalog",
            "name": "Zenodo",
            "url": "https://zenodo.org/",
            "versionDate": datetime.date.today().isoformat(),
            "archivedAt": url,
        },
        "_id": "ZENODO_" + record_id,
        "author": [],
        "identifier": "zenodo." + record_id,
        "url": url,
        "distribution": [
            {
                "@type": "DataDownload",
                "contentUrl": "https://zenodo.org/api/records/" + record_id + "/files-archive",
                "dateModified": date_modified,
            }
        ],
    }
    if date_modified:
        output["dateModified"] = date_modified

    # name / title
    title = root.find(f".//{NS}titles/{NS}title")
    if title is not None and title.text:
        if len(title.text) < 30000:
            output["name"] = title.text
        else:
            logger.info("Title too long for record %s: %s", record_id, title.text[:100] + "...")


    # description
    descriptions = [
        " ".join(desc.text.split())
        for desc in root.findall(f".//{NS}descriptions/{NS}description")
        if desc.text and desc.text.strip()
    ]
    if descriptions:
        output["description"] = "\n\n".join(descriptions)

    # datePublished
    if date_published := _date_published(root):
        output["datePublished"] = date_published

    # dateCreated
    created = root.findtext(f".//{NS}date[@dateType='Created']")
    if created and (date_created := _iso_date(created)):
        output["dateCreated"] = date_created

    # temporalCoverage
    if temporal_coverage := _temporal_coverage(root):
        output["temporalCoverage"] = temporal_coverage

    # spatialCoverage
    if spatial_coverage := _spatial_coverage(root):
        output["spatialCoverage"] = spatial_coverage

    # inLanguage
    language = root.find(f".//{NS}language")
    if language is not None and language.text:
        output["inLanguage"] = {"name": language.text}

    # keywords
    keywords = [s.text for s in root.findall(f".//{NS}subjects/{NS}subject") if s.text]
    if keywords:
        output["keywords"] = keywords

    # sdPublisher: Zenodo community related identifiers
    sdps = []
    for rel in root.findall(f".//{NS}relatedIdentifier"):
        if rel.text and "https://zenodo.org/communities/" in rel.text:
            sdps.append({"@type": "DataCatalog", "name": rel.text.rstrip("/").rsplit("/", 1)[-1], "url": rel.text})
    if sdps:
        output["sdPublisher"] = sdps

    # doi
    doi = root.find(f".//{NS}identifier[@identifierType='DOI']")
    if doi is not None and doi.text:
        output["doi"] = doi.text

    # @type
    rt = root.find(f".//{NS}resourceType[@resourceTypeGeneral]")
    if rt is not None:
        general = (rt.get("resourceTypeGeneral") or "").lower().replace(" ", "")
        specific = (rt.text or "").lower().replace(" ", "")
        if (general, specific) in types:
            output["@type"] = types[(general, specific)]
        else:
            missing_types[(general, specific)] = (general, specific)

    # authors
    for creator in root.findall(f".//{NS}creator"):
        author = {"@type": "Person"}
        name = creator.find(f"./{NS}creatorName")
        affiliation = creator.find(f"./{NS}affiliation")
        orcid = creator.find(f"./{NS}nameIdentifier[@nameIdentifierScheme='ORCID']")
        if name is not None:
            author["name"] = name.text
        # elasticsearch cannot index strings longer than 32766 chars
        if affiliation is not None and affiliation.text and len(affiliation.text) < 30000:
            author["affiliation"] = {"@type": "Organization", "name": affiliation.text}
            ror = (affiliation.get("affiliationIdentifier") or "").strip().rstrip("/")
            if ror and (affiliation.get("affiliationIdentifierScheme") or "").upper() == "ROR":
                author["affiliation"]["identifier"] = "https://ror.org/" + ror.rsplit("/", 1)[-1]
        if orcid is not None:
            author["identifier"] = orcid.text
        if author:
            output["author"].append(author)

    # license / conditionsOfAccess
    for right in root.findall(f".//{NS}rights"):
        right_uri = (right.get("rightsURI") or "").strip()
        if "openaccess" in right_uri.lower():
            output["conditionsOfAccess"] = "Open"
        elif "restrictedaccess" in right_uri.lower():
            output["conditionsOfAccess"] = "Restricted"
        elif "embargoedaccess" in right_uri.lower():
            output["conditionsOfAccess"] = "Embargoed"
        elif right_uri:
            output["license"] = right_uri

    # creativeWorkStatus: the depositor marked the record as replaced by another
    if root.find(f".//{NS}relatedIdentifier[@relationType='IsObsoletedBy']") is not None:
        output["creativeWorkStatus"] = "Retired"

    # citation, citedBy, isBasedOn, isBasisFor, hasPart
    related = {}
    pmids = []
    for rel in root.findall(f".//{NS}relatedIdentifier"):
        value = (rel.text or "").strip()
        if rel.get("relationType") not in RELATIONS or not value:
            continue
        field = RELATIONS[rel.get("relationType")]
        id_type = rel.get("relatedIdentifierType")
        general = rel.get("resourceTypeGeneral")
        if field == "citation" and not _is_publication(general, id_type, value):
            continue
        if general:
            work_type = "ScholarlyArticle" if general in PUBLICATION_TYPES else "CreativeWork"
        else:
            work_type = "ScholarlyArticle" if field in ("citation", "citedBy") else "CreativeWork"
        # the citations stage turns `pmids` into full citations
        if field == "citation" and id_type == "PMID" and value.isdigit():
            pmids.append(value)
            continue
        work = _related_work(id_type, value, field, work_type)
        if work and work not in related.setdefault(field, []):
            related[field].append(work)
    output.update(related)
    if pmids:
        output["pmids"] = ",".join(dict.fromkeys(pmids))

    # versioning (may rewrite _id / url / identifier / doi)
    _apply_version(output, root, url)

    # funding
    fundings = []
    for contributor in root.findall(f".//{NS}contributor[@contributorType='Funder']"):
        name = contributor.find(f"./{NS}contributorName")
        if name is not None:
            fundings.append({"@type": "MonetaryGrant", "funder": {"@type": "Organization", "name": name.text}})

    for funder in root.findall(f".//{NS}fundingReference"):
        funding = {"@type": "MonetaryGrant"}
        funder_identifier = funder.find(f".//{NS}funderIdentifier")
        funder_name = funder.find(f".//{NS}funderName")
        award_title = funder.find(f".//{NS}awardTitle")
        award_number = funder.find(f".//{NS}awardNumber")
        if funder_identifier is not None or funder_name is not None:
            funding = {"@type": "MonetaryGrant", "funder": {"@type": "Organization"}}
            if funder_identifier is not None and (identifier := _funder_identifier(funder_identifier)):
                funding["funder"]["identifier"] = identifier
            if funder_name is not None:
                funding["funder"]["name"] = funder_name.text
        if award_title is not None:
            funding["name"] = award_title.text
        if award_number is not None:
            funding["identifier"] = award_number.text
        if funding:
            funding["@type"] = "MonetaryGrant"
            fundings.append(funding)
    if fundings:
        output["funding"] = fundings

    # every doc has to have a type
    return output if output.get("@type") else None


def parse(url=TARBALL_URL, limit=None):
    """Stream the export tarball and yield transformed NDE docs."""
    missing_types = {}
    types = _build_type_mapping()
    resp = requests.get(url, stream=True)
    resp.raise_for_status()
    resp.raw.decode_content = True

    failed = []
    with tarfile.open(fileobj=resp.raw, mode="r|gz") as tar:
        members = itertools.islice(tar, limit) if limit else tar
        for count, member in enumerate(members, start=1):
            if count % 10000 == 0:
                logger.info("Processed %s records", count)
            if not member.isfile():
                continue
            record_id = os.path.splitext(os.path.basename(member.name))[0]
            content = tar.extractfile(member).read()
            try:
                doc = build_doc(content, record_id, types, missing_types)
            except Exception as e:
                # A single malformed record out of millions must not discard a
                # multi-hour crawl, but a broken transform must still fail loudly
                # rather than quietly publishing a fraction of Zenodo.
                logger.exception("Error processing record %s: %s", record_id, e)
                failed.append(record_id)
                if len(failed) > MAX_FAILED_RECORDS:
                    raise RuntimeError(
                        f"Stopping after {len(failed)} failed records (limit {MAX_FAILED_RECORDS}); "
                        f"most recent: {failed[-10:]}"
                    ) from e
                continue
            if doc is not None:
                yield doc

    logger.info("Finished processing %s records", count)
    if failed:
        logger.warning("Skipped %s malformed records: %s", len(failed), failed[:20])
    if missing_types:
        logger.warning("Missing type transformation: %s", list(missing_types.keys()))




