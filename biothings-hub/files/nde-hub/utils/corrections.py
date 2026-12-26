"""Curated sourceOrganization corrections.

Runs on every record. A correction in the nde-metadata-corrections GitHub
repository is a `<name>_correction.json` (the organizations, and optionally
`fundingIdentifiers`) with a `<name>_records.txt` (the records it applies to).
A matching record gains the correction's organizations in `sourceOrganization`,
flagged `correctionApproved`. The index built from GitHub is kept in cache.db,
where the uploader processes share it for a day.
"""

import fcntl
import json
import math

import requests
from config import logger, token

from .cache import DB_PATH, Cache
from .common import as_list

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
OWNER = "NIAID-Data-Ecosystem"
REPO = "nde-metadata-corrections"
PROD_DIR = "collections_corrections_production"
STAGING_DIR = "collections_corrections_staging"

# Each correction is `<name>_records.txt` plus `<name>_correction.json`.
RECORDS_SUFFIX = "_records.txt"

# Every uploader runs in its own process. One of them fetches the corrections
# from GitHub and stores the index under this key; the others read it for a day.
INDEX = Cache("corrections_index", normalize=False, max_age=86400)
_INDEX_KEY = "index"

# ---------------------------------------------------------------------------
# Module-level cache, loaded once per upload
# ---------------------------------------------------------------------------
_corrections_cache = None


def reset_caches():
    """Read the stored index again at the next upload, so a worker sees the daily refresh."""
    global _corrections_cache
    _corrections_cache = None


# ---------------------------------------------------------------------------
# GitHub helpers
# ---------------------------------------------------------------------------
def get_auth_headers(accept_header):
    """Headers for a GitHub API request, authorized when GITHUB_TOKEN is set."""
    headers = {"Accept": accept_header}
    if token:
        headers["Authorization"] = f"token {token}"
    return headers


def list_github_files(owner, repo, directory):
    """List the file names in a GitHub repository directory."""
    url = f"https://api.github.com/repos/{owner}/{repo}/contents/{directory}"
    headers = get_auth_headers("application/vnd.github.v3+json")
    response = requests.get(url, headers=headers, timeout=30)
    if response.status_code == 200:
        data = response.json()
        return [item["name"] for item in data if item["type"] == "file"]
    else:
        raise Exception(f"Error listing directory {directory}: {response.status_code} {response.text}")


def get_github_file_content(owner, repo, path):
    """Fetch raw file content from GitHub."""
    url = f"https://api.github.com/repos/{owner}/{repo}/contents/{path}"
    headers = get_auth_headers("application/vnd.github.v3.raw")
    response = requests.get(url, headers=headers, timeout=30)
    if response.status_code == 200:
        return response.text
    else:
        raise Exception(f"Error fetching {path}: {response.status_code} {response.text}")


# ---------------------------------------------------------------------------
# Parsing helpers
# ---------------------------------------------------------------------------
def get_record_ids(records_content):
    """Extract record ids from a records.txt: one URL per line, id in the `id=` parameter."""
    ids = []
    for line in records_content.strip().splitlines():
        line = line.strip()
        if line and "id=" in line:
            id_value = line.split("id=")[-1]
            ids.append(id_value.lower())
    return ids


def sanitize_org(org):
    """Set the schema type and replace a NaN `url` with an empty string."""
    org.setdefault("@type", "Organization")
    if "url" in org:
        url_val = org["url"]
        if isinstance(url_val, float) and math.isnan(url_val):
            org["url"] = ""
    return org


# ---------------------------------------------------------------------------
# Source-organization merging
# ---------------------------------------------------------------------------
def update_source_organization(record_metadata, correction_organizations, approved=True):
    """Merge correction organizations into the document's sourceOrganization.

    Deduplicated on lowercased name (or url), so applying the same correction
    twice is a no-op.
    """
    existing_orgs = [sanitize_org(org) for org in as_list(record_metadata.get("sourceOrganization"))]
    existing_org_identifiers = {
        (org.get("name") or org.get("url")).lower() for org in existing_orgs if (org.get("name") or org.get("url"))
    }

    for new_org in correction_organizations:
        new_org = sanitize_org(new_org)
        identifier = new_org.get("name") or new_org.get("url")
        if identifier and identifier.lower() not in existing_org_identifiers:
            new_org["correctionApproved"] = approved
            existing_orgs.append(new_org)
            existing_org_identifiers.add(identifier.lower())

    record_metadata["sourceOrganization"] = existing_orgs
    return record_metadata


# ---------------------------------------------------------------------------
# Correction file fetching
# ---------------------------------------------------------------------------
def fetch_correction_files(correction_name):
    """Fetch a correction's JSON and records path, trying production then staging.

    Returns (correction_json, approved, records_file_path). `approved` comes from
    the correction itself, defaulting to True in production and False in staging.
    """
    prod_correction_file = f"{PROD_DIR}/{correction_name}_correction.json"
    prod_records_file = f"{PROD_DIR}/{correction_name}{RECORDS_SUFFIX}"

    staging_correction_file = f"{STAGING_DIR}/{correction_name}_correction.json"
    staging_records_file = f"{STAGING_DIR}/{correction_name}{RECORDS_SUFFIX}"

    try:
        # Try production folder first.
        correction_content = get_github_file_content(OWNER, REPO, prod_correction_file)
        correction_json = json.loads(correction_content)
        approved = correction_json.get("approved", True)
        records_file_path = prod_records_file
    except Exception as prod_error:
        logger.debug("Production file for '%s' not found (%s). Trying staging folder.", correction_name, prod_error)
        correction_content = get_github_file_content(OWNER, REPO, staging_correction_file)
        correction_json = json.loads(correction_content)
        approved = correction_json.get("approved", False)
        records_file_path = staging_records_file

    return correction_json, approved, records_file_path


# ---------------------------------------------------------------------------
# Corrections index — built once per uploader process
# ---------------------------------------------------------------------------
def _build_corrections_index():
    """Fetch every correction from GitHub and build the lookup index::

        {
            "by_id": {
                "<record_id>": [
                    {"name": str, "organizations": list, "approved": bool}, ...
                ]
            },
            "by_funding": [
                {
                    "name": str,
                    "patterns": ["AI123456", ...],   # uppercased
                    "organizations": list,
                    "approved": bool
                }, ...
            ]
        }
    """
    index = {"by_id": {}, "by_funding": []}
    correction_names = {}  # name -> source_folder ("production" | "staging")

    # --- Discover correction names from production, then staging ---
    # Each correction is a pair of files sharing a base name; the records file is
    # what we list on, so every correction is discovered exactly once. Production
    # is scanned first and setdefault keeps it winning over a staging namesake.
    for directory, folder in ((PROD_DIR, "production"), (STAGING_DIR, "staging")):
        try:
            for fname in list_github_files(OWNER, REPO, directory):
                if fname.endswith(RECORDS_SUFFIX):
                    correction_names.setdefault(fname.removesuffix(RECORDS_SUFFIX), folder)
        except Exception as e:
            logger.error("Error listing %s corrections: %s", folder, e)

    logger.info("Discovered %s correction(s) to load", len(correction_names))

    # --- Load each correction ---
    for correction_name in list(correction_names.keys()):
        try:
            correction_json, approved, records_file_path = fetch_correction_files(correction_name)
            correction_orgs = correction_json.get("sourceOrganization", [])

            if not correction_orgs:
                logger.warning("Correction '%s' has no sourceOrganization - skipping", correction_name)
                continue

            # -- ID-based index --
            try:
                records_content = get_github_file_content(OWNER, REPO, records_file_path)
                record_ids = get_record_ids(records_content)
            except Exception as rec_err:
                logger.warning("Could not load records for '%s': %s", correction_name, rec_err)
                record_ids = []

            for rid in record_ids:
                index["by_id"].setdefault(rid, []).append(
                    {
                        "name": correction_name,
                        "organizations": correction_orgs,
                        "approved": approved,
                    }
                )

            # -- Funding-based index --
            funding_ids = correction_json.get("fundingIdentifiers", [])
            if funding_ids:
                # Normalize patterns to uppercase for case-insensitive matching.
                index["by_funding"].append(
                    {
                        "name": correction_name,
                        "patterns": [fid.upper() for fid in funding_ids if fid],
                        "organizations": correction_orgs,
                        "approved": approved,
                    }
                )

            logger.debug(
                "Loaded correction '%s': %s record IDs, %s funding patterns (approved=%s)",
                correction_name,
                len(record_ids),
                len(funding_ids),
                approved,
            )
        except Exception as e:
            logger.error("Error loading correction '%s': %s", correction_name, e)

    id_count = sum(len(v) for v in index["by_id"].values())
    logger.info("Corrections index built: %s ID mappings, %s funding-based entries", id_count, len(index["by_funding"]))
    return index


def _load_or_build_corrections_index():
    """The stored index, or a new one from GitHub, built by one process at a time."""
    if index := INDEX.get(_INDEX_KEY):
        return index
    with open(f"{DB_PATH}.corrections.lock", "a") as lock_file:
        fcntl.flock(lock_file, fcntl.LOCK_EX)
        # Another process may have stored it while this one waited.
        if index := INDEX.get(_INDEX_KEY):
            return index
        logger.info("Corrections index is missing or over a day old; refreshing it from GitHub")
        index = _build_corrections_index()
        if index["by_id"] or index["by_funding"]:
            INDEX.put(_INDEX_KEY, index)
            return index
        logger.warning("Correction refresh returned an empty index; using the stored one, if any")
        return INDEX.get_many([_INDEX_KEY], any_age=True).get(_INDEX_KEY, index)


def get_corrections_index():
    """Return the corrections index, loading it once per upload.

    The stored index is shared by uploader processes for a day. Until a
    refresh succeeds an empty index (or the stale stored one) is returned,
    letting documents flow through rather than failing the upload.
    """
    global _corrections_cache

    if _corrections_cache is None:
        try:
            _corrections_cache = _load_or_build_corrections_index()
        except Exception as e:
            logger.error("Failed to build corrections index: %s", e)
            _corrections_cache = {"by_id": {}, "by_funding": []}

    return _corrections_cache


# ---------------------------------------------------------------------------
# Funding-based matching
# ---------------------------------------------------------------------------
def _match_funding(doc_funding, funding_patterns):
    """True when one of the document's funding identifiers contains an uppercased pattern."""
    if not doc_funding or not funding_patterns:
        return False

    for fund_entry in as_list(doc_funding):
        if not isinstance(fund_entry, dict):
            continue
        identifier = fund_entry.get("identifier")
        if not identifier or not isinstance(identifier, str):
            continue
        identifier_upper = identifier.upper()
        for pattern in funding_patterns:
            if pattern in identifier_upper:
                return True
    return False


# ---------------------------------------------------------------------------
# The pipeline stage
# ---------------------------------------------------------------------------
def apply_corrections(docs, source=None):
    """Merge every matching correction into each record's sourceOrganization.

    A correction matches by record id (its `_records.txt` lists the record's
    `_id`) or by funding: one of its `fundingIdentifiers` patterns appears in a
    `funding.identifier`, which catches records added since that records list was
    last regenerated. A correction matching both ways is applied once.
    """
    index = get_corrections_index()
    for doc in docs:
        doc_id = doc.get("_id", "").lower()
        matches = [(correction, "ID") for correction in index["by_id"].get(doc_id, [])]
        matches += [
            (correction, "funding")
            for correction in index["by_funding"]
            if _match_funding(doc.get("funding"), correction["patterns"])
        ]

        applied = set()
        for correction, matched_by in matches:
            name, approved = correction["name"], correction["approved"]
            if name in applied:
                continue
            applied.add(name)
            update_source_organization(doc, correction["organizations"], approved)
            logger.debug(
                "Applied correction '%s' to '%s' (matched by %s, approved=%s)", name, doc_id, matched_by, approved
            )
        yield doc
