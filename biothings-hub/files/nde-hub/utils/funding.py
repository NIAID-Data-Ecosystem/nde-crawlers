"""Funding standardization.

Runs whenever a batch of records carries `funding`:

  * a `funding.identifier` that is an NIH project or contract number is looked
    up in NIH RePORTER and, on a match, the whole entry is replaced with
    RePORTER's grant; a grant RePORTER doesn't match keeps its funders, their
    Crossref Funder IDs replaced with ROR ids,
  * otherwise each `funding.funder` name is standardized against CrossRef,
    and a Crossref Funder ID is replaced with the funder's ROR id,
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
from .common import CONTACT_EMAIL, USER_AGENT, as_list, request_json

# normalize=False: both tables are keyed by the caller's own spelling -- grants by
# `_funding_key` (which strips every space, not just the ends) and funders by the
# raw name the source supplied.
FUNDING_LOOKUP = Cache("nih_grants", normalize=False)
FUNDERS = Cache("crossref_funders", normalize=False)
# Crossref Funder ID -> the ROR organization that lists it.
RORS = Cache("ror_funder_ids", normalize=False)

REPORTER_URL = "https://api.reporter.nih.gov/v2/projects/search"
ROR_URL = "https://api.ror.org/v2/organizations"
CROSSREF_FUNDERS_URL = "https://api.crossref.org/funders"
# Crossref answers 429 under load; a request with a `mailto` goes to its steadier "polite" pool.
_CROSSREF_SESSION = requests.Session()
_CROSSREF_SESSION.headers["User-Agent"] = USER_AGENT
# A Crossref Funder ID, bare or as a DOI, e.g. 100000865 or https://doi.org/10.13039/501100020018.
_CROSSREF_FUNDER_ID = re.compile(r"(?:https?://(?:dx\.)?doi\.org/)?(?:10\.13039/)?(\d{9,12})", re.IGNORECASE)
# [application type][activity code] IC serial[-support year[suffix]], e.g. 1R35GM130311-01A1.
# The group names are RePORTER's `project_num_split` fields.
_PROJECT_NUM = re.compile(
    r"(?P<appl_type_code>\d)?(?P<activity_code>[A-Z][A-Z0-9]{2})?\s*(?P<ic_code>[A-Z]{2})(?P<serial_num>\d{6})"
    r"(?:-?(?P<support_year>\d{2})(?P<suffix_code>[A-Z]\d{1,2})?)?"
)
# A contract number, e.g. N01WH032122-000 or 75N93019C00001-0-9999-1. RePORTER doesn't split
# contract numbers, so one matches only the row with that exact project number.
_CONTRACT_NUM = re.compile(r"(?:N[04]\d|75N|2[67]\d{4}|AAI)[A-Z0-9]*\d{5}[A-Z0-9-]*")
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


def _funding_key(identifier):
    return identifier.replace(" ", "").lower()


def _crossref_funders(name):
    """Crossref's funder search for `name`, retrying connection errors, 429 and 5xx (honoring Retry-After)."""
    params = {"query": name}
    if CONTACT_EMAIL:
        params["mailto"] = CONTACT_EMAIL
    return request_json("GET", CROSSREF_FUNDERS_URL, session=_CROSSREF_SESSION, params=params)


def standardize_funder(funder):
    """Standardize a funder name against CrossRef, caching hits and misses."""
    if cached := FUNDERS.get(funder):
        # Older rows predate @type always being set.
        cached.setdefault("@type", "Organization")
        return cached

    funder_name = re.sub(r"\([^)]*\)", "", funder).strip().replace("&", "and")
    funder_acronym_list = re.findall(r"\(([^)]*)\)", funder)
    funder_acronym = funder_acronym_list[0] if funder_acronym_list else ""

    try:
        data = _crossref_funders(funder_name)
    except (requests.RequestException, ValueError) as e:
        logger.error("Error fetching funder %r from CrossRef API: %s", funder_name, e)
        return {"name": funder, "@type": "Organization"}

    funder_dict = {}
    if "message" not in data or "items" not in data["message"]:
        logger.debug("No message in response for %s", funder_name)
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
        logger.debug("NO FUNDING INFORMATION FOUND FOR %s", funder_name)
        funder_dict = {"name": funder, "@type": "Organization"}
    else:
        try:
            _add_ror(funder_dict)
        except (requests.RequestException, ValueError) as e:
            logger.error("Error fetching ROR id for %s: %s", funder_dict["identifier"], e)
            return funder_dict

    FUNDERS.put(funder, funder_dict)
    return funder_dict


def _ror(crossref_id):
    """{"id", "parent"} of the ROR organization listing Crossref Funder ID `crossref_id`, or None when none does.

    A ROR error raises requests.RequestException or ValueError, and nothing is stored.
    """
    if cached := RORS.get(crossref_id):
        return cached
    if RORS.misses([crossref_id]):
        return None
    items = request_json("GET", ROR_URL, params={"query.advanced": f'external_ids.all:"{crossref_id}"'}).get("items")
    if not items:
        RORS.miss_many([crossref_id])
        return None
    ror = {"id": items[0]["id"]}
    if parents := [r["label"] for r in items[0].get("relationships", []) if r.get("type") == "parent"]:
        ror["parent"] = parents[0]
    RORS.put(crossref_id, ror)
    return ror


def _add_ror(funder_dict):
    """Replace the Crossref Funder ID with the ROR id of the organization listing it, adding its parent's name."""
    if ror := _ror(funder_dict["identifier"]):
        funder_dict["identifier"] = ror["id"]
        if parent := ror.get("parent"):
            funder_dict["parentOrganization"] = parent


def _as_ror(identifier):
    """A source's funder identifier, a Crossref Funder ID replaced with its ROR id when ROR lists it."""
    if match := _CROSSREF_FUNDER_ID.fullmatch(str(identifier).strip()):
        try:
            if ror := _ror(match[1]):
                return ror["id"]
        except (requests.RequestException, ValueError) as e:
            logger.error("Error fetching ROR id for %s: %s", identifier, e)
    return identifier


def _standardized(funder):
    """The standardized form of `funder`, keeping the identifiers the source gave and the stage did not.

    A source's Crossref Funder ID is compared, and kept, as its ROR id, like the stage's own.
    """
    standardized = dict(standardize_funder(funder["name"]))
    identifiers = as_list(standardized.get("identifier"))
    extra = []
    for identifier in as_list(funder.get("identifier")):
        if identifier and (identifier := _as_ror(identifier)) not in identifiers + extra:
            extra.append(identifier)
    if extra:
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


def _funder_ids_as_ror(entry):
    """Replace the Crossref Funder IDs of `entry`'s funders with their ROR ids."""
    for funder in as_list(entry.get("funder")):
        if isinstance(funder, dict) and funder.get("identifier"):
            identifiers = []
            for identifier in as_list(funder["identifier"]):
                if (identifier := _as_ror(identifier)) not in identifiers:
                    identifiers.append(identifier)
            funder["identifier"] = identifiers[0] if len(identifiers) == 1 else identifiers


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


def standardize_funding(docs, source=None):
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
                # A curated grant replaces the whole entry; a miss keeps it, its funders' Crossref Funder IDs as ROR ids.
                if cached := funding_cache.get(_funding_key(identifier)):
                    cached = _ensure_funding_types(cached)
                    # A PubMed grant stays marked as one.
                    entries[i] = dict(cached, fromPMID=True) if entry.get("fromPMID") else cached
                else:
                    _funder_ids_as_ror(entry)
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
    """{key: grant, or None when RePORTER has no match} for the `keys` that are NIH project or contract numbers.

    Answers and misses are stored. After a failed request the remaining keys are left out.
    """
    by_project, contracts = {}, {}
    for key in keys:
        if parts := _project_num(key):
            # Every fiscal year of the project: the activity code if given, IC and serial number.
            project = (parts["activity_code"] or "") + parts["ic_code"] + parts["serial_num"]
            by_project.setdefault(project, []).append((key, parts))
        elif _CONTRACT_NUM.fullmatch(key.upper()):
            contracts[key.upper()] = key

    answered = {}
    for projects in batched(sorted(by_project) + sorted(contracts), _REPORTER_REQUEST_SIZE):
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
        by_number = {row.get("project_num"): row for row in rows}
        for project in projects:
            if project in contracts:
                row = by_number.get(project)
                answered[contracts[project]] = build_funding_dict(row) if row else None
                continue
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
    """RePORTER's JSON answer to `body`."""
    time.sleep(_REPORTER_PAUSE)
    return request_json("POST", REPORTER_URL, json=body)


def build_funding_dict(funding_info):
    """Map a RePORTER project onto our MonetaryGrant shape."""
    funding_dict = {"@type": "MonetaryGrant"}
    if appl_id := funding_info.get("appl_id"):
        funding_dict["url"] = f"https://reporter.nih.gov/project-details/{appl_id}"
    if project_num := funding_info.get("project_num"):
        funding_dict["identifier"] = project_num
    if split := funding_info.get("project_num_split"):
        funding_dict["projectNumSplit"] = {_camel_case(key): value for key, value in split.items()}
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


def _camel_case(name):
    first, *rest = name.split("_")
    return first + "".join(word.title() for word in rest)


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
        employees.append(employee)
    return employees
