"""Curated measurementTechnique mappings.

Runs for records with a `measurementTechnique` when the source has a mapping
CSV in `/data/nde-hub/standardizers/measurement_technique_lookup/`. Each row
maps a repository technique to an ontology term, optionally routing it to a
different field (`Field` column, e.g. `keywords`). A row whose manually mapped
term is `DELETE` removes the repository technique instead, and one whose term
is `NONE` leaves it as the repository gives it.

The CSVs are curated in the "mt mappings" Google Sheet; when the hub is
configured for it, each upload refreshes the source's CSV from its tab first
(`drive_lookups.py`).
"""

import csv
from functools import cache

import requests
from config import logger
from rdflib import Graph, URIRef
from rdflib.namespace import RDFS, SKOS

from .common import dict_entries, ols_label

LOOKUP_DIR = "/data/nde-hub/standardizers/measurement_technique_lookup"

# Curators map placeholder techniques ("Not available", "not known") to this.
DELETE = "DELETE"
# And a technique no ontology has a term for yet to this: it stays in the record, without a term.
NO_TERM = "NONE"


def lookup_file(source):
    return f"{LOOKUP_DIR}/{source}.csv"


def get_identifier(url):
    """Extract the ontology term identifier from its URL."""
    parts = url.split("_")
    return parts[-1] if parts[-1] else "0000"


@cache
def fetch_term_name_from_url(url):
    """Fetch an ontology term's label, preferring OLS then the raw RDF. None if unavailable.

    Unbounded: the URLs come from the curated technique CSVs, so the key space is
    bounded by those files, and the values are short labels.
    """
    try:
        # Ontobee URLs carry the real IRI as a query parameter.
        if "ontobee.org" in url:
            if "?iri=" in url:
                return ols_label(url.split("?iri=")[-1])
            return None

        if label := ols_label(url):
            return label

        response = requests.get(
            url,
            timeout=10,
            headers={"Accept": "application/rdf+xml, text/turtle, application/ld+json"},
        )
        response.raise_for_status()

        graph = Graph()
        for rdf_format in ("xml", "turtle"):
            try:
                graph.parse(data=response.text, format=rdf_format)
                break
            except Exception:
                continue
        else:
            return None

        term_uri = URIRef(url)
        for predicate in (RDFS.label, SKOS.prefLabel):
            for _, _, label in graph.triples((term_uri, predicate, None)):
                if label and str(label).strip():
                    return str(label)
        return None
    except Exception as e:
        logger.warning("Failed to fetch term from %s: %s", url, e)
        return None


@cache
def load_mapping(source):
    """Load a source's technique mapping: {repository technique: [target terms]}.

    Term names come from the ontology URL when it resolves, falling back to the
    manually mapped term and then to the repository's own wording. A technique
    mapped to DELETE maps to no terms, so it is dropped. Cached, since resolving
    the URLs costs a request each.
    """
    mapping = {}
    with open(lookup_file(source), "r", newline="", encoding="utf-8") as csvfile:
        for row in csv.DictReader(csvfile):
            repo_technique = row["Repository Technique"].strip()
            manually_mapped = row["Manually Mapped Term"].strip() if row["Manually Mapped Term"] else ""
            url = (row.get("URL") or "").strip()

            if manually_mapped.upper() == DELETE:
                mapping.setdefault(repo_technique, [])
                continue
            if manually_mapped.upper() == NO_TERM:
                # Read as a term it would be named "NONE", which the placeholder cleanup then removes.
                continue

            if not url:
                # Nothing to fetch, and no identifier to take from it: the term keeps its mapped name.
                logger.warning("%s: the row for %r has no URL; fill it in in the mapping sheet", source, repo_technique)
            entry = {
                "@type": "DefinedTerm",
                "name": (url and fetch_term_name_from_url(url)) or manually_mapped or repo_technique,
                "inDefinedTermSet": row["Ontology"].strip(),
                "isCurated": True,
                "field": row.get("Field", "measurementTechnique").strip() or "measurementTechnique",
            }
            if url:
                entry["url"] = url
                entry["identifier"] = get_identifier(url)
            mapping.setdefault(repo_technique, []).append(entry)
    logger.info("Loaded %s measurementTechnique mappings for %s", len(mapping), source)
    return mapping


def reset_caches():
    """Re-read the mapping CSVs on the next upload. Term labels stay cached."""
    load_mapping.cache_clear()


def append_to_field(doc, field, new_entry):
    """Append `new_entry` to `doc[field]`, making it a list if it isn't one."""
    if field in doc:
        if isinstance(doc[field], list):
            doc[field].append(new_entry)
        else:
            doc[field] = [doc[field], new_entry]
    else:
        doc[field] = [new_entry]


def _apply_mapping(doc, mapping):
    new_mt = []
    mapped = set()
    for item in dict_entries(doc, "measurementTechnique"):
        original_name = item.get("name")
        if original_name not in mapping:
            new_mt.append(item)
            continue
        for map_record in mapping[original_name]:
            new_entry = dict(map_record)
            target_field = new_entry.pop("field", "measurementTechnique")
            new_entry["originalName"] = original_name
            if target_field == "measurementTechnique":
                # Several repository techniques can map to one term; keep its first.
                key = new_entry.get("url") or new_entry["name"].lower()
                if key not in mapped:
                    mapped.add(key)
                    new_mt.append(new_entry)
            elif target_field == "keywords":
                append_to_field(doc, target_field, new_entry["name"])
            else:
                append_to_field(doc, target_field, new_entry)

    if new_mt:
        doc["measurementTechnique"] = new_mt
    else:
        doc.pop("measurementTechnique", None)
    return doc


def process_measurement_technique(docs, source):
    """Standardize the measurementTechnique of every record in one batch."""
    mapping = load_mapping(source)
    for doc in docs:
        yield _apply_mapping(doc, mapping)
