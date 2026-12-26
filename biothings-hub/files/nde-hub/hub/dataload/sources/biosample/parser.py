import json
import os
from pathlib import Path

import orjson
from config import logger
from utils import as_list
from utils.sex import add_sex
from utils.terms import taxon_details

# Metagenomes stay in species until the curators decide where they go; True files them by the lineage rule.
METAGENOMES_TO_INFECTIOUS_AGENT = False
# NCBI's "metagenomes", an ancestor of every metagenome taxon.
METAGENOMES_TAXON = 408169


def load_sex_mapping():
    with open(Path(__file__).resolve().parent / "sex_mappings.json", "r") as f:
        return json.load(f)


def apply_sex_mapping(doc, sex_mapping):
    sex = doc.pop("sex", None)
    if sex:
        if not isinstance(sex, list):
            sex = [sex]
        for s in sex:
            add_sex(s, doc, sex_mapping)
    return doc


def parse_sex(data_folder):
    """
    Parse a GEO SOFT platform file into a dictionary.
    Each key is the SOFT field (e.g., '!Platform_title'), value is a list if repeated, or a string.
    """
    sex_mapping = load_sex_mapping()

    with open(os.path.join(data_folder, "data.ndjson"), "rb") as f:
        for line in f:
            doc = orjson.loads(line)
            yield apply_sex_mapping(doc, sex_mapping)


def _taxon_id(entry):
    taxon_id = str(entry.get("identifier") or "").strip() if isinstance(entry, dict) else ""
    return taxon_id if taxon_id.isdigit() else None


def _is_infectious_agent(term):
    """True when the hub's lineage rule classifies the taxon as an infectiousAgent."""
    lineage = term.get("lineage")
    if not lineage or term.get("classification") != "infectiousAgent":
        return False
    return METAGENOMES_TO_INFECTIOUS_AGENT or all(item.get("taxonId") != METAGENOMES_TAXON for item in lineage)


def _set_field(doc, field, values):
    if values:
        doc[field] = values[0] if len(values) == 1 else values
    else:
        doc.pop(field, None)


def file_infectious_agents(docs):
    """Move the species entries whose taxon the hub classifies as an infectiousAgent to infectiousAgent.

    The classification is the terms stage's, from the taxon's UniProt lineage (`terms.taxon_details`, cached in
    cache.db). A taxon without a lineage, or one that couldn't be looked up, stays in species. Returns the number
    of entries moved.
    """
    taxon_ids = {taxon_id for doc in docs for entry in as_list(doc.get("species")) if (taxon_id := _taxon_id(entry))}
    if not taxon_ids:
        return 0
    try:
        details, _ = taxon_details(taxon_ids)
    except Exception as e:
        logger.warning("BioSample: lookup of %s taxa failed, their species entries stay: %s", len(taxon_ids), e)
        return 0
    agents = {taxon_id for taxon_id, term in details.items() if _is_infectious_agent(term)}
    moved = 0
    for doc in docs:
        species, infectious_agents = [], []
        for entry in as_list(doc.get("species")):
            (infectious_agents if _taxon_id(entry) in agents else species).append(entry)
        if infectious_agents:
            moved += len(infectious_agents)
            _set_field(doc, "species", species)
            _set_field(doc, "infectiousAgent", as_list(doc.get("infectiousAgent")) + infectious_agents)
    return moved
