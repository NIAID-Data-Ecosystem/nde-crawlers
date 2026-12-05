"""Curated disambiguatingDescription summaries.

Runs when the source has a CSV in `/data/nde-hub/disambiguating_descriptions/`
mapping record ids to a processed summary. ImmPort's is curated in the "GPT
Summary Generation" Google Sheet and refreshed from it before each upload when
the hub is configured for it (`drive_lookups.py`); the others are local only.
"""

import csv
from functools import cache

from config import logger

LOOKUP_DIR = "/data/nde-hub/disambiguating_descriptions"


def lookup_file(source):
    return f"{LOOKUP_DIR}/{source}.csv"


@cache
def load_descriptions(source):
    """Load a source's summaries: {record id: disambiguating description}."""
    with open(lookup_file(source), "r") as file:
        descriptions = {row["_id"].lower(): row["Processed Summary"] for row in csv.DictReader(file)}
    logger.info("Loaded %s disambiguating descriptions for %s", len(descriptions), source)
    return descriptions


def reset_caches():
    """Re-read the summary CSVs on the next upload."""
    load_descriptions.cache_clear()


def add_disambiguating_description(docs, source):
    """Add the curated disambiguatingDescription to every record in one batch."""
    descriptions = load_descriptions(source)
    for doc in docs:
        if description := descriptions.get(doc["_id"].lower()):
            doc["disambiguatingDescription"] = description
        yield doc
