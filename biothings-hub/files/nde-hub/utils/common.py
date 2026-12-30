"""Small helpers shared by the upload pipeline stages."""

import functools
import os
import re
import time
import traceback
from datetime import date

import config
import orjson
import requests
from config import logger

from .cache import Cache

DESCRIPTION_ENRICHMENT_TYPES = frozenset({"Dataset", "DataCollection", "ResourceCatalog"})

PROJECT_URL = "https://github.com/NIAID-Data-Ecosystem/nde-crawlers"
# A project address API operators can write to, set in config_local.py. Unset, none is sent.
CONTACT_EMAIL = getattr(config, "NDE_CONTACT_EMAIL", None) or None
# Sent instead of requests' default, so an API can tell the hub's traffic apart and reach the project.
USER_AGENT = f"NDE-hub ({PROJECT_URL}" + (f"; mailto:{CONTACT_EMAIL}" if CONTACT_EMAIL else "") + ")"


def retry(retry_num, retry_sleep_sec):
    """Retry a function `retry_num` times, sleeping `retry_sleep_sec` between attempts."""

    def decorator(func):
        @functools.wraps(func)
        def wrapper(*args, **kwargs):
            last_exc = None
            for attempt in range(retry_num):
                try:
                    return func(*args, **kwargs)
                except Exception as err:
                    last_exc = err
                    logger.error(err)
                    logger.error(traceback.format_exc())
                    time.sleep(retry_sleep_sec)
                logger.debug("Retrying failed func %s. Trying attempt %s of %s.", func, attempt + 1, retry_num)
            logger.error("func %s retry failed", func)
            raise Exception(
                "Exceed max retry num: {} failed. Last error: {!r}".format(retry_num, last_exc)
            ) from last_exc

        return wrapper

    return decorator


_ATTEMPTS = 5
_RETRY_STATUSES = frozenset({429, 500, 502, 503, 504})
_RETRY_SECONDS = 5
_MAX_RETRY_AFTER = 120
_TIMEOUT = (10, 120)


def request(method, url, session=None, **kwargs):
    """The response from `url`, retrying connection errors and 429/5xx (honoring Retry-After).

    `session`, a requests.Session, reuses its connections and headers; without one each call connects anew.
    """
    for attempt in range(1, _ATTEMPTS + 1):
        try:
            response = (session or requests).request(method, url, timeout=_TIMEOUT, **kwargs)
        except (requests.ConnectionError, requests.Timeout) as error:
            if attempt == _ATTEMPTS:
                raise
            reason, delay = type(error).__name__, _RETRY_SECONDS * attempt
        else:
            if response.status_code not in _RETRY_STATUSES or attempt == _ATTEMPTS:
                response.raise_for_status()
                return response
            reason, delay = f"HTTP {response.status_code}", _retry_after(response, _RETRY_SECONDS * attempt)
        logger.warning("%.200s failed (%s); retrying in %ss", url, reason, delay)
        time.sleep(delay)


def request_json(method, url, session=None, **kwargs):
    """JSON from `url`, with the retries of `request`."""
    return request(method, url, session, **kwargs).json()


def _retry_after(response, default):
    try:
        return min(int(response.headers["Retry-After"]), _MAX_RETRY_AFTER)
    except (KeyError, ValueError):
        return default


OLS_TERMS_URL = "https://www.ebi.ac.uk/ols4/api/terms"
# term IRI -> label, only for labels OLS returned
OLS_LABELS = Cache("ols_labels", normalize=False)


def ols_label(iri):
    """A term's label from the EBI Ontology Lookup Service, kept in cache.db. None when OLS gives none."""
    if label := OLS_LABELS.get(iri):
        return label
    try:
        response = requests.get(OLS_TERMS_URL, params={"iri": iri}, timeout=30)
        response.raise_for_status()
        terms = response.json().get("_embedded", {}).get("terms") or []
    except (requests.RequestException, ValueError) as e:
        logger.warning("OLS lookup of %s failed: %s", iri, e)
        return None
    label = terms[0].get("label") if terms else None
    if label:
        OLS_LABELS.put(iri, label)
    return label


def iter_ndjson(data_folder, filename="data.ndjson"):
    """Yield documents from `<data_folder>/<filename>`, skipping blank lines."""
    path = os.path.join(os.fspath(data_folder), filename)
    with open(path, "rb") as f:
        for line_number, line in enumerate(f, 1):
            if not line.strip():
                continue
            try:
                yield orjson.loads(line)
            except orjson.JSONDecodeError as e:
                raise ValueError(f"Invalid JSON on line {line_number} of {path}: {e}") from e


def as_list(value):
    """Normalize a schema field that may be a single object, a list, or missing, to a list."""
    if value is None:
        return []
    if isinstance(value, list):
        return value
    return [value]


def _iter_string_values(value):
    if isinstance(value, str):
        yield value
    elif isinstance(value, dict):
        for item in value.values():
            yield from _iter_string_values(item)
    elif isinstance(value, (list, tuple, set)):
        for item in value:
            yield from _iter_string_values(item)


def _record_types(doc):
    return {value.strip() for value in _iter_string_values(doc.get("@type"))}


def is_biosample_record(doc):
    """True when a Sample record declares the BioSample additional type."""
    return "Sample" in _record_types(doc) and any(
        value.strip() == "BioSample" for value in _iter_string_values(doc.get("additionalType"))
    )


def supports_description_enrichment(doc):
    """True for resource records and BioSample-flavoured Sample records."""
    record_types = _record_types(doc)
    if record_types & DESCRIPTION_ENRICHMENT_TYPES:
        return True

    return is_biosample_record(doc)


def supports_term_standardization(doc):
    """True unless the record is a non-BioSample Sample."""
    record_types = _record_types(doc)
    return "Sample" not in record_types or is_biosample_record(doc)


def dict_entries(doc, field):
    """Yield the dict entries of `doc[field]`, tolerating a single dict or a list."""
    for entry in as_list(doc.get(field)):
        if isinstance(entry, dict):
            yield entry


def in_catalog(doc, name):
    """True when an `includedInDataCatalog` entry, or its `name`, is `name` (lowercase), ignoring case and spaces."""
    return any(
        value.strip().lower() == name
        for catalog in as_list(doc.get("includedInDataCatalog"))
        for value in _iter_string_values(catalog.get("name") if isinstance(catalog, dict) else catalog)
    )


_MONTHS = {
    name: number
    for number, name in enumerate(
        ("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"), 1
    )
}


def partial_date(year, month=None, day=None):
    """ISO date of only the parts given, or None if they are not a real date."""
    try:
        date(year, month or 1, day or 1)
    except (TypeError, ValueError):
        return None
    if month is None:
        return f"{year:04d}"
    if day is None:
        return f"{year:04d}-{month:02d}"
    return f"{year:04d}-{month:02d}-{day:02d}"


def pubmed_date(pubdate):
    """The parts of a PubMed date it states: '2016 Oct 14', '2019 Mar', '2019'.

    Seasons and month ranges keep only the year, day ranges the month. Nothing is filled in.
    """
    parts = pubdate.split()
    if not parts or not re.fullmatch(r"\d{4}", parts[0]):
        return None
    year = int(parts[0])
    month = _MONTHS.get(parts[1].casefold()) if len(parts) > 1 else None
    if not month or parts[2:3] == ["-"]:
        return partial_date(year)
    if len(parts) > 2 and parts[2].isdigit():
        return partial_date(year, month, int(parts[2])) or partial_date(year, month)
    return partial_date(year, month)
