"""Funding standardization.

Runs whenever a batch of records carries `funding`:

  * a `funding.identifier` that is an NIH project number is looked up in NIH
    RePORTER and, on a match, the whole entry is replaced with RePORTER's grant,
  * otherwise each `funding.funder` name is standardized against CrossRef,
  * a grant listed earlier in the record (the same entry, or the same
    identifier and URL) is dropped.

Both lookups are cached (`cache.Cache`), so a repeat run costs no HTTP
requests.
"""

import json
import re
import time
from itertools import batched

import requests
from config import logger

from .cache import Cache
from .common import as_list

# normalize=False: both tables are keyed by the caller's own spelling -- grants by
# `_funding_key` (which strips every space, not just the ends) and funders by the
# raw name the source supplied.
FUNDING_LOOKUP = Cache("nih_grants", normalize=False)
FUNDERS = Cache("crossref_funders", normalize=False)

REPORTER_URL = "https://api.reporter.nih.gov/v2/projects/search"
# [application type][activity code] IC serial[-support year[suffix]], e.g. 1R35GM130311-01A1.
# The group names are RePORTER's `project_num_split` fields.
_PROJECT_NUM = re.compile(
    r"(?P<appl_type_code>\d)?(?P<activity_code>[A-Z][A-Z0-9]{2})?\s*(?P<ic_code>[A-Z]{2})(?P<serial_num>\d{6})"
    r"(?:-?(?P<support_year>\d{2})(?P<suffix_code>[A-Z]\d{1,2})?)?"
)
_REPORTER_FIELDS = [
    "ApplId",
    "FiscalYear",
    "ProjectNum",
    "ProjectNumSplit",
    "ProjectTitle",
    "ProjectStartDate",
    "ProjectEndDate",
    "FullFoa",
    "ProgramOfficers",
    "AwardAmount",
    "AgencyIcFundings",
    "AgencyIcAdmin",
]
# Project numbers per request. A page holds at most 500 results; paging stops at offset 14,999.
_REPORTER_REQUEST_SIZE = 500
_REPORTER_PAGE = 500
_REPORTER_MAX_RESULTS = 15000
# RePORTER asks for at most one request a second.
_REPORTER_PAUSE = 1
_ATTEMPTS = 5
_RETRY_STATUSES = frozenset({429, 500, 502, 503, 504})
_RETRY_SECONDS = 5
_MAX_RETRY_AFTER = 120
_TIMEOUT = (10, 120)


def _funding_key(identifier):
    return identifier.replace(" ", "").lower()


def standardize_funder(funder):
    """Standardize a funder name against CrossRef, caching hits and misses."""
    if cached := FUNDERS.get(funder):
        # Older rows predate @type always being set.
        cached.setdefault("@type", "Organization")
        return cached

    funder_name = re.sub(r"\([^)]*\)", "", funder).strip().replace("&", "and")
    funder_acronym_list = re.findall(r"\(([^)]*)\)", funder)
    funder_acronym = funder_acronym_list[0] if funder_acronym_list else ""
    url = f"https://api.crossref.org/funders?query={funder_name}"

    try:
        response = requests.get(url)
        response.raise_for_status()
        data = response.json()
    except (requests.exceptions.RequestException, json.JSONDecodeError) as e:
        logger.error("Error fetching funder from CrossRef API: %s", e)
        return {"name": funder, "@type": "Organization"}

    funder_dict = {}
    if "message" not in data or "items" not in data["message"]:
        logger.debug("No message in response for %s, %s", funder_name, url)
    else:
        for item in data["message"]["items"]:
            alt_names = [alt_name.lower() for alt_name in item.get("alt-names", [])]
            if item["name"].lower() == funder_name.lower() or (funder_acronym and funder_acronym.lower() in alt_names):
                funder_dict = {
                    "@type": "Organization",
                    "name": item["name"],
                    "alternateName": item.get("alt-names", []),
                    "identifier": item["id"],
                }
                break

    if not funder_dict:
        logger.debug("NO FUNDING INFORMATION FOUND FOR %s, %s", funder_name, url)
        funder_dict = {"name": funder, "@type": "Organization"}

    FUNDERS.put(funder, funder_dict)
    return funder_dict


def _standardized(funder):
    """The standardized form of `funder`, keeping the identifiers the source gave and CrossRef did not."""
    standardized = dict(standardize_funder(funder["name"]))
    identifiers = as_list(standardized.get("identifier"))
    if extra := [i for i in as_list(funder.get("identifier")) if i and i not in identifiers]:
        identifiers += extra
        standardized["identifier"] = identifiers[0] if len(identifiers) == 1 else identifiers
    return standardized


def _standardize_funders(entry):
    """Standardize `entry["funder"]`, which may be a single funder or a list."""
    funder = entry.get("funder")
    if isinstance(funder, dict):
        if funder.get("name"):
            entry["funder"] = _standardized(funder)
    elif isinstance(funder, list):
        for i, funder_dict in enumerate(funder):
            if isinstance(funder_dict, dict) and funder_dict.get("name"):
                funder[i] = _standardized(funder_dict)


def _ensure_funding_types(entry):
    """Backfill types on a grant and its utility-created nested objects."""
    entry.setdefault("@type", "MonetaryGrant")
    for funder in as_list(entry.get("funder")):
        if not isinstance(funder, dict):
            continue
        funder.setdefault("@type", "Organization")
        for employee in as_list(funder.get("employee")):
            if isinstance(employee, dict):
                employee.setdefault("@type", "Person")
    for work in as_list(entry.get("isBasedOn")):
        if isinstance(work, dict):
            work.setdefault("@type", "CreativeWork")
    return entry


def _without_repeats(entries):
    """`entries` without a grant listed earlier: the same entry, or the same identifier and URL."""
    seen, kept = set(), []
    for entry in entries:
        keys = {json.dumps(entry, sort_keys=True)}
        if isinstance(entry, dict) and entry.get("identifier") and entry.get("url"):
            keys.add((str(entry["identifier"]), str(entry["url"])))
        if not keys & seen:
            seen |= keys
            kept.append(entry)
    return kept


def standardize_funding(docs):
    """Standardize the funding of one batch of records."""
    docs = list(docs)

    funding_ids = {
        _funding_key(entry["identifier"])
        for doc in docs
        for entry in as_list(doc.get("funding"))
        if isinstance(entry, dict) and entry.get("identifier")
    }
    funding_cache = FUNDING_LOOKUP.get_many(funding_ids)
    if unknown := funding_ids - funding_cache.keys() - FUNDING_LOOKUP.misses(funding_ids):
        answered = _reporter_grants(unknown)
        funding_cache |= {key: grant for key, grant in answered.items() if grant}
        # An id RePORTER didn't answer for keeps its cached grant, whatever its age.
        funding_cache |= FUNDING_LOOKUP.get_many(unknown - answered.keys(), any_age=True)
    logger.debug("NIH grants for %s of %s funding identifiers", len(funding_cache), len(funding_ids))

    for doc in docs:
        funding = doc.get("funding")
        if not funding:
            yield doc
            continue

        entries = as_list(funding)
        for i, entry in enumerate(entries):
            if not isinstance(entry, dict):
                continue
            _ensure_funding_types(entry)
            if identifier := entry.get("identifier"):
                # A curated grant replaces the whole entry; a miss leaves it untouched.
                if cached := funding_cache.get(_funding_key(identifier)):
                    cached = _ensure_funding_types(cached)
                    # A PubMed grant stays marked as one.
                    entries[i] = dict(cached, fromPMID=True) if entry.get("fromPMID") else cached
                continue
            if entry.get("fromPMID"):
                # citations standardized its funder from the PubMed agency name.
                continue
            try:
                _standardize_funders(entry)
            except Exception as e:
                logger.error("ERROR standardizing funder for %s, skipping: %s", doc.get("_id", "unknown id"), e)

        # citations appends PubMed grants without checking the record's own.
        entries = _without_repeats(entries)
        doc["funding"] = entries if isinstance(funding, list) else entries[0]
        yield doc


# ---------------------------------------------------------------------------
# NIH RePORTER grants
# ---------------------------------------------------------------------------
def _project_num(key):
    """The parts of NIH project number `key`, read without "NIH" and without a dash before a letter; else None."""
    return _PROJECT_NUM.fullmatch(re.sub(r"-(?=[A-Z])", "", key.upper().replace("NIH", "").strip()))


def _reporter_grants(keys):
    """{key: grant, or None when RePORTER has no match} for the `keys` that are NIH project numbers.

    Answers and misses are stored. After a failed request the remaining keys are left out.
    """
    by_project = {}
    for key in keys:
        if parts := _project_num(key):
            # Every fiscal year of the project: the activity code if given, IC and serial number.
            project = (parts["activity_code"] or "") + parts["ic_code"] + parts["serial_num"]
            by_project.setdefault(project, []).append((key, parts))

    answered = {}
    for projects in batched(sorted(by_project), _REPORTER_REQUEST_SIZE):
        try:
            rows = _reporter_search(list(projects))
        except (requests.RequestException, ValueError, KeyError, TypeError) as error:
            # ValueError: not JSON; KeyError, TypeError: JSON without `meta` or `results`.
            logger.warning("NIH RePORTER failed (%r); the batch's remaining grants are left as they are", error)
            break
        by_serial = {}
        for row in rows:
            split = row.get("project_num_split") or {}
            by_serial.setdefault((split.get("ic_code"), split.get("serial_num")), []).append(row)
        for project in projects:
            for key, parts in by_project[project]:
                candidates = by_serial.get((parts["ic_code"], parts["serial_num"]), [])
                row = _first_year_project([row for row in candidates if _matches(parts, row)])
                answered[key] = build_funding_dict(row) if row else None

    if answered:
        FUNDING_LOOKUP.put_many({key: grant for key, grant in answered.items() if grant})
        FUNDING_LOOKUP.miss_many([key for key, grant in answered.items() if not grant])
        found = sum(1 for grant in answered.values() if grant)
        logger.info("NIH RePORTER: %s of %s project numbers found", found, len(answered))
    return answered


def _matches(parts, row):
    """True when RePORTER's `row` is the project, or the year of it, that `parts` names."""
    split = row.get("project_num_split") or {}
    return all(value is None or split.get(field) == value for field, value in parts.groupdict().items())


def _first_year_project(rows):
    """The project of the earliest fiscal year: the largest award, then a new application (type 1), then the first."""
    if not rows:
        return None
    year = min(row["fiscal_year"] for row in rows)
    first = [row for row in rows if row["fiscal_year"] == year]
    if len(first) == 1:
        return first[0]
    awarded = [row for row in first if row.get("award_amount") is not None]
    if not awarded:
        return None
    largest = max(row["award_amount"] for row in awarded)
    top = [row for row in awarded if row["award_amount"] == largest]
    return next((row for row in top if row["project_num_split"].get("appl_type_code") == "1"), top[0])


def _reporter_search(project_nums):
    """RePORTER's projects for `project_nums`, subprojects left out."""
    rows = []
    for offset in range(0, _REPORTER_MAX_RESULTS, _REPORTER_PAGE):
        body = _reporter_post(
            {
                "criteria": {"project_nums": project_nums, "exclude_subprojects": True},
                "include_fields": _REPORTER_FIELDS,
                "offset": offset,
                "limit": _REPORTER_PAGE,
                # Unique per row. Pages sorted by fiscal_year repeat some rows and skip others.
                "sort_field": "appl_id",
                "sort_order": "asc",
            }
        )
        total = body["meta"]["total"]
        if total > _REPORTER_MAX_RESULTS and len(project_nums) > 1:
            # Results past the 15,000th can't be paged to: search each half.
            half = len(project_nums) // 2
            return _reporter_search(project_nums[:half]) + _reporter_search(project_nums[half:])
        rows += body["results"]
        if offset + _REPORTER_PAGE >= total:
            break
    return rows


def _reporter_post(body):
    """RePORTER's JSON answer to `body`, retrying connection errors and 429/5xx (honoring Retry-After)."""
    for attempt in range(1, _ATTEMPTS + 1):
        time.sleep(_REPORTER_PAUSE)
        try:
            response = requests.post(REPORTER_URL, json=body, timeout=_TIMEOUT)
        except (requests.ConnectionError, requests.Timeout) as error:
            if attempt == _ATTEMPTS:
                raise
            reason, delay = type(error).__name__, _RETRY_SECONDS * attempt
        else:
            if response.status_code not in _RETRY_STATUSES or attempt == _ATTEMPTS:
                response.raise_for_status()
                return response.json()
            reason, delay = f"HTTP {response.status_code}", _retry_after(response, _RETRY_SECONDS * attempt)
        logger.warning("NIH RePORTER failed (%s); retrying in %ss", reason, delay)
        time.sleep(delay)


def _retry_after(response, default):
    try:
        return min(int(response.headers["Retry-After"]), _MAX_RETRY_AFTER)
    except (KeyError, ValueError):
        return default


def build_funding_dict(funding_info):
    """Map a RePORTER project onto our MonetaryGrant shape."""
    funding_dict = {"@type": "MonetaryGrant"}
    if appl_id := funding_info.get("appl_id"):
        funding_dict["url"] = f"https://reporter.nih.gov/project-details/{appl_id}"
    if project_num := funding_info.get("project_num"):
        funding_dict["identifier"] = project_num
    if project_title := funding_info.get("project_title"):
        funding_dict["name"] = project_title

    funders = []
    admin = (funding_info.get("agency_ic_admin") or {}).get("name")
    for ic_funding in funding_info.get("agency_ic_fundings") or []:
        # Some ICs have no name, e.g. RL (BRH) on 5U01FD007223-05.
        if not ic_funding.get("name"):
            continue
        standardized_funder_dict = standardize_funder(ic_funding["name"])
        if standardized_funder_dict["name"] == admin:
            if employees := _build_employees(funding_info.get("program_officers")):
                standardized_funder_dict["employee"] = employees
        funders.append(standardized_funder_dict)

    if project_start_date := funding_info.get("project_start_date"):
        funding_dict["startDate"] = project_start_date.split("T")[0]
    if project_end_date := funding_info.get("project_end_date"):
        funding_dict["endDate"] = project_end_date.split("T")[0]
    if full_foa := funding_info.get("full_foa"):
        funding_dict["isBasedOn"] = {"@type": "CreativeWork", "identifier": full_foa}
    if funders:
        funding_dict["funder"] = funders
    return funding_dict


def _build_employees(program_officers):
    employees = []
    for officer in program_officers or []:
        employee = {"@type": "Person"}
        first_name = officer.get("first_name")
        last_name = officer.get("last_name")
        if first_name:
            employee["givenName"] = first_name
        if last_name:
            employee["familyName"] = last_name
        if first_name and last_name:
            employee["name"] = f"{first_name} {last_name}"
        # Program officers' e-mail addresses are left out, as authors' are.
        employees.append(employee)
    return employees
