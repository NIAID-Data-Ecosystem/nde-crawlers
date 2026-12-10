"""Taxonomy lineage for the taxonomy browser.

Adds `_meta.lineage` to the record types the portal exposes, from the numeric
taxonomy identifiers on `species` / `infectiousAgent`. Taxon lookups are cached
(`cache.Cache`) so they persist across runs.
"""

from functools import cache
from itertools import batched

from biothings_client import get_client
from config import logger

from .cache import Cache
from .common import _iter_string_values, _record_types, dict_entries, supports_description_enrichment

_TAXA_CHUNK_SIZE = 1000
_BIOTOOLS_CATALOG_NAME = "bio.tools"

# taxid -> its ancestors' taxids
LINEAGES = Cache("taxon_lineage", normalize=False)
# taxid -> its parent's taxid, or None
PARENTS = Cache("taxon_parent", normalize=False)


@cache
def _client():
    return get_client("taxon")


def _is_biotools_record(record):
    return any(
        value.strip().lower() == _BIOTOOLS_CATALOG_NAME
        for catalog in dict_entries(record, "includedInDataCatalog")
        for value in _iter_string_values(catalog.get("name"))
    )


def _should_annotate_lineage(record):
    """True for resource records, BioSample samples and bio.tools ComputationalTools."""
    return supports_description_enrichment(record) or (
        "ComputationalTool" in _record_types(record) and _is_biotools_record(record)
    )


def _extract_taxids(record):
    taxids = set()
    for field in ("species", "infectiousAgent"):
        for item in dict_entries(record, field):
            taxid = str(item.get("identifier"))
            if taxid.isdigit():
                taxids.add(int(taxid))
    return taxids


def _cached(table, taxon_ids):
    return {int(taxid): value for taxid, value in table.get_many(taxon_ids).items()}


def _taxa(taxon_ids):
    """(taxid, ancestors, parent taxid or None) of each of `taxon_ids` MyTaxon knows."""
    for chunk in batched(sorted(taxon_ids), _TAXA_CHUNK_SIZE):
        for info in _client().gettaxa(list(chunk)):
            if info.get("taxid") is not None:
                yield info["taxid"], info.get("lineage", []), info.get("parent_taxid") or None


def _taxon_info(taxon_ids):
    """({taxid: ancestors}, {taxid: parent}) for `taxon_ids` and their ancestors, from the cache or MyTaxon."""
    lineages = _cached(LINEAGES, taxon_ids)
    new_lineages, new_parents = {}, {}
    for taxid, lineage, parent in _taxa(taxon_ids - lineages.keys()):
        new_lineages[taxid], new_parents[taxid] = lineage, parent
    lineages.update(new_lineages)

    ancestors = taxon_ids.union(*lineages.values())
    parents = new_parents | _cached(PARENTS, ancestors - new_parents.keys())
    try:
        for taxid, _, parent in _taxa(ancestors - parents.keys()):
            parents[taxid] = new_parents[taxid] = parent
    except Exception as e:
        logger.error("Error fetching lineage taxon info: %s", e)

    LINEAGES.put_many(new_lineages)
    PARENTS.put_many(new_parents)
    return lineages, parents


def process_lineage(docs, source=None):
    """Set `_meta.lineage` on the portal-visible records of one batch that have numeric taxonomy IDs.

    Removed from the other records.
    """
    docs = list(docs)
    taxids_by_doc = [_extract_taxids(doc) if _should_annotate_lineage(doc) else set() for doc in docs]
    lineages, parents = _taxon_info(set().union(*taxids_by_doc))
    for doc, taxids in zip(docs, taxids_by_doc):
        # taxon -> its parent, for the record's taxa and their ancestors
        taxa = {}
        for taxid in taxids:
            for taxon in [*lineages.get(taxid, []), taxid]:
                taxa[taxon] = None if taxon == 1 else parents.get(taxon)
        if taxa:
            doc.setdefault("_meta", {})["lineage"] = [
                {"taxon": taxon} if parent is None else {"taxon": taxon, "parent_taxon": parent}
                for taxon, parent in taxa.items()
            ]
        elif isinstance(doc.get("_meta"), dict):
            doc["_meta"].pop("lineage", None)
    return docs
