import datetime
import json

# import time
import logging
import re

# from xml.etree import ElementTree
from oai_helper import oai_helper

# from sickle import Sickle
from sql_database import NDEDatabase

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s", level=logging.INFO, datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger("nde-logger")

# Inline markup Figshare keeps in titles: <b>…</b>, <i>Solanum tuberosum</i>, sp<sup>3</sup>.
TITLE_MARKUP = re.compile(r"</?(?:a|b|br|div|em|font|i|p|small|span|strong|sub|sup|u)\b[^>]*>", re.IGNORECASE)
BLOCK_MARKUP = re.compile(r"</?(?:br|div|p)\b", re.IGNORECASE)
ORCID = re.compile(r"(\d{4})-?(\d{4})-?(\d{4})-?(\d{3}[\dX])", re.IGNORECASE)
# Grant numbers typed into the sponsor field: NIH project numbers (5R01AI161973-02,
# R01HL149883, AI095380) and NIH contract numbers (HHSN275201800001I, 75N93019C00051).
GRANT_ID = re.compile(
    r"\b(?:\d?(?:[A-Z][A-Z0-9]{2})?[A-Z]{2}\d{6}(?:-\d{2}[A-Z0-9]*)?|HHSN\d{8,}[A-Z]{0,2}|75N\d{5}[A-Z]\d{5})\b",
    re.IGNORECASE,
)
# Sponsor entries saying there was no funding: placeholders ("None", "N/A") and
# publisher boilerplate ("The author(s) reported there is no funding associated ...").
NO_FUNDING = re.compile(
    r"^(?:none|nil|null|n/?a|no|not applicable|no fund(?:ing|s)?|unfunded|not funded)$"
    r"|^no fund(?:ing|s)\b"
    r"|^this (?:paper|research|study|work|article) "
    r"(?:was not funded|received no |did not receive any (?:specific )?(?:grant|funding))"
    r"|^(?:the )?authors?(?:\(s\))? (?:reported|declare[sd]?|received)(?: that)?(?: there (?:is|was))? "
    r"no (?:specific )?(?:fund|financial support|grant)",
    re.IGNORECASE,
)
# Figshare writes "0" as the grant number of a sponsor entered without one.
NO_GRANT_NUMBER = {"0", "na", "n/a", "", "none", "null"}
NO_DATE = "1753-01-01"


def clean_title(title):
    """A title without the HTML markup Figshare keeps in it."""
    title = TITLE_MARKUP.sub(lambda tag: " " if BLOCK_MARKUP.match(tag.group(0)) else "", title)
    return " ".join(title.split())


def creator_name(creator):
    """A dc:creator ("Family, Given") without the "None" Figshare writes for a missing part.

    An author recorded only by email address comes through as "None, None" or
    "None, someone@example.org"; neither is a name, so both give None.
    """
    if not isinstance(creator, str):
        return None
    name = ", ".join(part.strip() for part in creator.split(",") if part.strip() not in ("", "None"))
    if not name or "@" in name:
        return None
    return name


def map_funding(sponsors, grantnumbers):
    """Pair each sponsor with the grant number at the same position."""
    fundings = []
    for idx, sponsor in enumerate(sponsors):
        sponsor = " ".join(sponsor.split()) if isinstance(sponsor, str) else ""
        grant = grantnumbers[idx] if idx < len(grantnumbers) else None
        grant = grant.strip() if isinstance(grant, str) else ""
        if grant.lower() in NO_GRANT_NUMBER:
            grant = ""
        if sponsor.lower() in NO_GRANT_NUMBER or NO_FUNDING.search(sponsor.strip(" .!")):
            sponsor = ""

        funding = {"@type": "MonetaryGrant"}
        if grant:
            funding["identifier"] = grant
        elif sponsor and (GRANT_ID.fullmatch(sponsor) or not re.search(r"[^\W\d_]", sponsor)):
            # The sponsor is itself a grant number, as in "R01HL149883" or "2024/01868".
            if re.search(r"\d", sponsor):
                funding["identifier"] = sponsor
            sponsor = ""
        elif sponsor and (match := GRANT_ID.search(sponsor)):
            # A funding statement that names a grant; the statement stays as the funder.
            funding["identifier"] = match.group(0)
        if sponsor and not GRANT_ID.fullmatch(sponsor):
            funding["funder"] = {"@type": "Organization", "name": sponsor}
        if len(funding) > 1:
            fundings.append(funding)
    return fundings


class Figshare(NDEDatabase):
    SQL_DB = "figshare_filter.db"
    EXPIRE = datetime.timedelta(days=90)

    # sickle = Sickle('https://api.figshare.com/v2/oai',
    #                 max_retries=10, default_retry_after=20)

    def load_cache(self):
        # """Retrives the raw data using a sickle request and formats so dump can store it into the cache table
        # Returns:
        #     A tuple (_id, data formatted as a json string)
        # """
        # records = self.sickle.ListRecords(
        #     metadataPrefix='uketd_dc', ignore_deleted=True)

        # while True:
        #     try:
        #         # get the next item
        #         record = records.next()
        #         count += 1
        #         if count % 100 == 0:
        #             time.sleep(1)
        #             logger.info("Loading cache. Loaded %s records", count)

        #         if count % 1000 == 0:
        #             raise StopIteration

        #         # in each doc we want record.identifier and record stored
        #         doc = {'header': dict(record.header), 'metadata': record.metadata,
        #                'xml': ElementTree.tostring(record.xml, encoding='unicode')}

        #         yield (record.header.identifier, json.dumps(doc))

        #     except StopIteration:
        #         logger.info("Finished Loading. Total Records: %s", count)
        #         # if StopIteration is raised, break from loop
        #         break

        records = oai_helper()
        count = 0
        for record in records:
            count += 1
            yield record
        logger.info("Finished Loading. Total Records: %s", count)

    def parse(self, records):
        # used to test single record
        # record = sickle.GetRecord(
        #     identifier='oai:figshare.com:article/5849037', metadataPrefix='uketd_dc')
        # TODO parse time
        count = 0
        for record in records:
            data = json.loads(record[1])
            metadata = data["metadata"]

            # testing for missing properties
            # for key in metadata:
            #     if key not in properties:
            #         missing.append(key)

            count += 1
            if count % 1000 == 0:
                logger.info("Parsed %s records", count)
                # logging missing properties
                # if len(missing):
                #     logger.info(f'Missing {missing}')

            output = {
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "Figshare",
                    "versionDate": datetime.date.today().isoformat(),
                    "url": "https://figshare.com",
                },
            }
            if title := metadata.get("title"):
                output["name"] = clean_title(title[0])

            if creators := metadata.get("creator"):
                creator_list = []
                for position, creator in enumerate(creators):
                    if not (name := creator_name(creator)):
                        continue
                    author = {"@type": "Person", "name": name}
                    # uketd_dc gives the first author's ORCID, unhyphenated, and only theirs.
                    if position == 0 and (orcid := ORCID.search(str((metadata.get("authoridentifier") or [""])[0]))):
                        author["identifier"] = "-".join(orcid.groups()).upper()
                        author["url"] = f"https://orcid.org/{author['identifier']}"
                    creator_list.append(author)
                if creator_list:
                    output["author"] = creator_list

            # TODO
            # checking if covid related article for outbreak api
            #     for keyword in subject:
            #         if keyword.lower() in covid_keywords:
            #             output['outbreakapi'] = True
            #         else:
            #             output['outbreakapi'] = False
            if subject := metadata.get("subject"):
                output["keywords"] = subject

            if description := metadata.get("description"):
                output["description"] = description[0]
            if description == None:
                if abstract := metadata.get("abstract"):
                    output["description"] = abstract[0]

            # Figshare dates some records (Taylor & Francis items) 1753-01-01, its "no date".
            # dc:date otherwise repeats the OAI datestamp, which still says when the record changed.
            dates = [d for d in metadata.get("date") or [] if not str(d).startswith(NO_DATE)]
            if date := (dates or [data.get("header", {}).get("datestamp")])[0]:
                output["dateModified"] = datetime.datetime.strptime(date, "%Y-%m-%dT%H:%M:%S%z").strftime("%Y-%m-%d")

            # sdPublsher = publisher > instituion/department > figshare
            if publisher := metadata.get("publisher"):
                output["sdPublisher"] = {"@type": "DataCatalog", "name": publisher[0]}
            if publisher == None:
                institution = metadata.get("institution")
                department = metadata.get("department")
                if institution and department:
                    if institution[0] != department[0]:
                        output["sdPublisher"] = {"@type": "DataCatalog", "name": institution[0] + "/" + department[0]}
                    else:
                        output["sdPublisher"] = {"@type": "DataCatalog", "name": institution[0]}
                else:
                    output["sdPublisher"] = {"@type": "DataCatalog", "name": "figshare"}

            if type := metadata.get("type"):
                if len(type) > 1:
                    if type[0] == type[1]:
                        if type[0] == "Software":
                            output["@type"] = "ComputationalTool"
                        else:
                            output["@type"] = type[0]
                    else:
                        output["@type"] = "Collection"
                        # The figshare type is not an NDE @type; keep it in
                        # additionalType so hasPart stays a valid CreativeWork.
                        output["hasPart"] = [{"@type": "CreativeWork", "additionalType": t} for t in type]
                else:
                    output["@type"] = "Collection"
                    output["hasPart"] = {"@type": "CreativeWork", "additionalType": type[0]}

            if identifier := metadata.get("identifier"):
                for el in identifier:
                    # ['10.6084/m9.figshare.5849037.v1',
                    #  {'@xsi:type': 'dcterms:URI', '#text': 'https://ndownloader.figshare.com/files/10368390'}]
                    if isinstance(el, dict):
                        el = el.get("#text")
                    if el is not None:
                        if "ndownloader" in el:
                            output["distribution"] = {"@type": "DataDownload", "contentUrl": el}
                        elif "10." in el:
                            output["doi"] = el
            if identifier == None:
                if reference := metadata.get("isReferencedBy"):
                    output["doi"] = reference[0]

            # An embargoed item lists no download until its embargo ends.
            embargo = str((metadata.get("embargodate") or [""])[0])[:10]
            if embargo > datetime.date.today().isoformat():
                output["conditionsOfAccess"] = "Embargoed"
            elif "distribution" in output:
                output["conditionsOfAccess"] = "Open"
                output["isAccessibleForFree"] = True

            if language := metadata.get("language"):
                output["inLanguage"] = {"name": language[0]}
            if relation := metadata.get("relation"):
                url = relation[0]
                output["url"] = url
                output["includedInDataCatalog"]["archivedAt"] = url
                output["_id"] = "Figshare_" + relation[0].split("/")[-1]
                output["identifier"] = relation[0].split("/")[-1]
            if license := metadata.get("license"):
                output["license"] = license[0]
            if (issued := metadata.get("issued")) and not str(issued[0]).startswith(NO_DATE):
                output["datePublished"] = issued[0]

            # Each sponsor pairs with the grant number at its position. A user-entered
            # sponsor has grant number "0" and may itself be a grant number or a statement
            # that there was no funding.
            if fundings := map_funding(metadata.get("sponsor") or [], metadata.get("grantnumber") or []):
                output["funding"] = fundings[0] if len(fundings) == 1 else fundings

            yield output

    def update_cache(self):
        """If cache is not expired get the new records to add to the cache since last_updated"""

        last_updated = self.retreive_last_updated()

        # get all the records since last_updated to add into current cache
        # logger.info("Updating cache from %s", last_updated)
        # records = self.sickle.ListRecords(**{
        #     'metadataPrefix': 'uketd_dc',
        #     'ignore_deleted': True,
        #     'from': last_updated
        # }
        # )
        records = oai_helper(last_updated)
        count = 0
        for record in records:
            count += 1
            yield record
        logger.info("Finished updating cache. Total new records: %s", count)

        # # Very similar to load_cache()
        # count = 0
        # while True:
        #     try:
        #         # get the next item
        #         record = records.next()
        #         count += 1
        #         if count % 100 == 0:
        #             time.sleep(1)
        #             logger.info(
        #                 "Updating cache. %s new updated records", count)

        #         # in each doc we want record.identifier and record stored
        #         doc = {'header': dict(record.header), 'metadata': record.metadata,
        #                'xml': ElementTree.tostring(record.xml, encoding='unicode')}

        #         yield (record.header.identifier, json.dumps(doc))

        #     except StopIteration:
        #         logger.info(
        #             "Finished updating cache. Total new records: %s", count)
        #         # if StopIteration is raised, break from loop
        #         break

        self.insert_last_updated()
