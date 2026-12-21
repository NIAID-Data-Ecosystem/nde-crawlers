import json
import logging
import time
from datetime import datetime, timedelta
from xml.etree import ElementTree

import requests
import xmltodict
from requests.adapters import HTTPAdapter, Retry

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s", level=logging.INFO, datefmt="%Y-%m-%d %H:%M:%S"
)
logger = logging.getLogger("nde-logger")


def clean_metadata(metadata):
    # Used to clean up dictionary keys and convert values to lists
    result = {}
    for k, v in metadata.items():
        if "@" not in k:
            if not isinstance(v, list):
                result[k.split(":")[-1]] = [v]
            else:
                result[k.split(":")[-1]] = v
    return result


def date_range(start_date, end_date, delta):
    current_date = start_date
    while current_date <= end_date:
        yield current_date
        current_date += delta


def harvest_urls(last_updated=None):
    """The ListRecords requests for every dataset, in yearly windows, or for those since `last_updated`.

    Figshare applies `until` as an exclusive bound at the start of the day it
    falls on: a window ending 2025-12-18T23:59:59Z leaves out all of 2025-12-18.
    So each window ends exactly where the next one starts.
    """
    base_url = "https://api.figshare.com/v2/oai?verb=ListRecords&metadataPrefix=uketd_dc&set=item_type_3"
    if last_updated:
        return [f"{base_url}&from={last_updated}"]
    delta = timedelta(days=365)  # One year interval
    return [
        f"{base_url}&from={start:%Y-%m-%dT%H:%M:%SZ}&until={start + delta:%Y-%m-%dT%H:%M:%SZ}"
        for start in date_range(datetime(1975, 1, 1), datetime.now(), delta)
    ]


class BadResumptionToken(RuntimeError):
    pass


def read_page(response):
    """The parsed ListRecords answer. Raises unless it is a page of the list or noRecordsMatch."""
    if response.status_code != 200:
        raise RuntimeError(f"HTTP {response.status_code} from {response.url}")
    response_dict = xmltodict.parse(response.text, dict_constructor=dict)
    oai = response_dict.get("OAI-PMH")
    if not isinstance(oai, dict):
        raise RuntimeError(f"No OAI-PMH answer from {response.url}")
    error = oai.get("error")
    if error is not None:
        code = error.get("@code") if isinstance(error, dict) else None
        if code != "noRecordsMatch":
            error_class = BadResumptionToken if code == "badResumptionToken" else RuntimeError
            raise error_class(f"OAI-PMH error {error} from {response.url}")
    elif "ListRecords" not in oai:
        raise RuntimeError(f"No ListRecords in the answer from {response.url}")
    return response_dict


def resumption_token(response_dict):
    """The resumption token, or None where the list ends: no token, an empty one, or noRecordsMatch."""
    token = (response_dict["OAI-PMH"].get("ListRecords") or {}).get("resumptionToken")
    return (token.get("#text") if isinstance(token, dict) else token) or None


def oai_helper(last_updated=None):
    for url in harvest_urls(last_updated):
        logger.info("Fetching %s", url)

        count = 0

        # Retry logic to handle 500 errors
        s = requests.Session()
        retries = Retry(
            total=60, backoff_factor=60, status_forcelist=[500, 502, 503, 504]
        )  # Retry every minute for 60 minutes
        s.mount("https://", HTTPAdapter(max_retries=retries))

        now = datetime.now()
        response = s.get(url)

        logger.info("Response size: %s", len(response.content))
        logger.info("Response status: %s", response.status_code)

        response_string = response.text
        response_dict = read_page(response)

        # Check if records exist
        try:
            records = response_dict["OAI-PMH"]["ListRecords"]["record"]
        except (KeyError, TypeError):
            logger.info("Could not find records in response")
            logger.info(response_dict)
            records = []

        if not isinstance(records, list):
            records = [records]

        for record in records:
            # Here we check if the record is a deleted record, if it is we ignore it
            header = record["header"]
            identifier = header["identifier"]
            logger.info("Current Record: %s", identifier)

            if "status" in header and header["status"] == "deleted":
                logger.info("Record %s has been deleted. Not saving record to cache.", header["identifier"])
            else:
                count += 1
                metadata = record["metadata"]["uketd_dc:uketddc"]
                metadata = clean_metadata(metadata)

                xml = ElementTree.fromstring(response_string)
                doc = {"header": header, "metadata": metadata, "xml": ElementTree.tostring(xml, encoding="unicode")}

                yield (identifier, json.dumps(doc))
        end = datetime.now()
        logger.info("Time taken to request and store response: %s", end - now)
        resumptionToken = resumption_token(response_dict)
        if not resumptionToken:
            logger.info("Could not find resumptionToken in response")
            logger.info(response_dict)
            continue

        restarts = 0
        # We will repeat the above since we do not have the resumptionToken defined until AFTER the first request
        while True:
            logger.info("Continuing to next page...")
            try:
                # With the resumptionToken defined we can now start looping through each request
                now = datetime.now()
                page_url = f"https://api.figshare.com/v2/oai?verb=ListRecords&resumptionToken={resumptionToken}"
                response = s.get(page_url if resumptionToken else url)

                logger.info("Response size: %s", len(response.content))
                logger.info("Response status: %s", response.status_code)

                response_string = response.text
                try:
                    response_dict = read_page(response)
                except BadResumptionToken:
                    # Figshare's tokens expire an hour after issue: harvest the window again, at most 3 times.
                    if (restarts := restarts + 1) > 3:
                        raise
                    logger.warning("Bad resumptionToken; restarting %s (%s/3)", url, restarts)
                    resumptionToken = None
                    continue

                try:
                    records = response_dict["OAI-PMH"]["ListRecords"]["record"]
                except (KeyError, TypeError):
                    logger.info("Could not find records in response")
                    logger.info(response_dict)
                    logger.info("Checking if there is another page")
                    if resumptionToken := resumption_token(response_dict):
                        logger.info("Found resumptionToken: %s", resumptionToken)
                        continue
                    logger.info("Could not find resumptionToken in response")
                    break
                if not isinstance(records, list):
                    records = [records]

                for record in records:
                    try:
                        header = record["header"]
                    except (KeyError, TypeError):
                        logger.info("Could not find header in record")
                        logger.info(record)
                        continue
                    identifier = header["identifier"]

                    logger.info("Current Record: %s", identifier)

                    if header and "status" in header and header["status"] == "deleted":
                        logger.info("Record %s has been deleted. Not saving record to cache.", header["identifier"])
                    else:
                        count += 1

                        metadata = record["metadata"]["uketd_dc:uketddc"]
                        metadata = clean_metadata(metadata)

                        xml = ElementTree.fromstring(response_string)
                        doc = {
                            "header": header,
                            "metadata": metadata,
                            "xml": ElementTree.tostring(xml, encoding="unicode"),
                        }

                        yield (identifier, json.dumps(doc))
                end = datetime.now()
                logger.info("Time taken to request and store response: %s", end - now)

                if count % 100 == 0:
                    time.sleep(1)
                    logger.info("Sleeping for 1 second")
                    logger.info("Retrieved %s records", count)

                logger.info("Getting resumptionToken...")
                resumptionToken = resumption_token(response_dict)
                if not resumptionToken:
                    logger.info("Could not find resumptionToken in response")
                    logger.info(response_dict)
                    break
                logger.info("Found resumptionToken: %s", resumptionToken)

            except StopIteration:
                logger.info("Finished retrieving %s records", count)
                break
