"""Species, infectiousAgent and healthCondition standardization.

Runs whenever a batch of records carries any of those three fields. Each term
is resolved in this order:

  1. the standardized terms cached by mention (`SPECIES_TERMS`,
     `HEALTH_CONDITION_TERMS`), matched on name, original name or any alternate
     name,
  2. the NCBI taxon id the record gives with the name; a taxonomy URL given
     as the name counts as one,
  3. for a name without a usable id, the one taxon NCBI Taxonomy lists under
     it (`TAXON_NAMES`, asked of MyTaxon): under the whole name, the name
     without a trailing qualifier, or the organism name it starts with. The
     taxon the name was resolved to before (`SPECIES_DETAILS`) stays where
     its own names bear the name out and NCBI lists no other taxon under as
     long a part of it. An influenza label that isn't NCBI's is resolved to
     NCBI's name for its subtype or type.

The taxon's details come from UniProt taxonomy (`taxon_details`), asked for 500
taxa a request. A name that stands for no taxon, or for several, stays as the
source gave it and is remembered as a miss, so runs in the next 90 days don't
ask again. Species are split into `species` (hosts) and `infectiousAgent` from
their UniProt lineage.
"""

import datetime
import json
import re
from collections import Counter
from itertools import batched
from urllib.parse import quote

import requests
from config import logger

from .cache import Cache
from .common import USER_AGENT, as_list, dict_entries, request, request_json
from .taxonomy import PLACEHOLDER_TAXA, classify_from_lineage
from .term_matching import term_labels

_TERM_FIELDS = ("species", "infectiousAgent", "healthCondition")
_SPECIES_FIELDS = ("species", "infectiousAgent")

# Flags that mean a term has already been standardized by someone else.
_STANDARDIZED_FLAGS = ("curatedBy", "fromPMID", "fromEXTRACT")

_TAXID_RE = re.compile(r"^\d+$")
# A taxon's page or IRI: UniProt or NCBI taxonomy, or an OBO NCBITaxon IRI.
_TAXON_URL = re.compile(
    r"^https?://\S*?(?:/taxonomy/|/NCBITaxon_|ncbi\.nlm\.nih\.gov/\S*?[?&]id=)(\d+)(?:[/?&#]\S*)?$", re.IGNORECASE
)

# What a source puts around a taxon name: quotes, a taxon id before a "|", and after the name a
# qualifier in brackets or a taxon id ("Homo sapiens (human)", "Mus <mouse, genus>", "Bos taurus|9913").
_QUOTED = re.compile(r"""^(["'])(.*)\1$""")
_LEADING_ID = re.compile(r"^\d+\s*\|\s*")
_TRAILING_QUALIFIER = re.compile(r"\s*(?:\([^()]*\)|<[^<>]*>|\|\s*\d+)\s*$")
_MAX_LEADING_WORDS = 6
_MAX_NAME_LENGTH = 250
# Words after an organism name that make the name about something else: a virus or phage of the
# organism, a mixture or a cross, or infected or derived material.
_OTHER_THING = frozenset(
    {
        "and",
        "associated",
        "cell",
        "cells",
        "clone",
        "infected",
        "infection",
        "or",
        "phage",
        "phages",
        "plasmid",
        "tissue",
        "vector",
        "viroid",
        "virus",
        "viruses",
        "with",
    }
)
_VIRUS_WORD = re.compile(r"(?:virus|viruses|phage|phages)$")
# A separator of two names, or the sign of a cross: ";" and "," where they end a word, "x" before another name.
_MIXTURE = re.compile(r"[&|]|[;,](?=\s|$)|(?:^|\s)[+/×](?:\s|$)|(?:^|\s)x(?:\s+[^\W\d]+\b|\s*$)")
_TOKEN = re.compile(r"[^\W_]+")
# The author citation after a name NCBI lists only with one:
# "Agrobacterium rhizogenes (Riker et al. 1930) Conn 1942 (Approved Lists 1980)".
_AUTHORITY = re.compile(r"^[(\[]?[A-Z][^/]*[a-z][^/]*[\s,](?:1[6-9]|20)\d\d\)?(?: \(Approved Lists 1980\))?$")
# An influenza A subtype ("Influenza A H3N2", "A/Puerto Rico/8/1934 (H1N1)"), and the type in a label
# ("Influenza B") or at the start of a strain designation ("B/Brisbane/60/2008").
_FLU_SUBTYPE = re.compile(r"\bh\d{1,2}n\d{1,2}\b")
_FLU_TYPE = re.compile(
    r"\binfluenza (?:virus )?(?:\w+-)?([abcd])\b|^(?:\w+-)?([abcd])/[^/]+(?:/[^/]+)*/\d+/\d{2,4}(?!\d)"
)
_FLU_MIXED = re.compile(r"[;,&|+]|\b(?:and|or|with)\b")

MYTAXON_QUERY_URL = "https://t.biothings.io/v1/query"
# {field: rank of its names}. The fields with one name per taxon are matched whole, ignoring case.
# The synonym fields are tokenized: a hit only shares the name's words, and is compared here.
_NAME_FIELDS = {"scientific_name": 0, "common_name": 1, "genbank_common_name": 1}
_SYNONYM_FIELDS = {"uniprot_name": 2, "other_names": 2}
_MYTAXON_CHUNK_SIZE = 1000
# Hits asked for per name, then for the few names with that many, and how many of those names go in one request.
_MYTAXON_HITS = 30
_MYTAXON_MAX_HITS = 1000
_MYTAXON_MAX_HITS_CHUNK_SIZE = 50
_MYTAXON_SESSION = requests.Session()
_MYTAXON_SESSION.headers["User-Agent"] = USER_AGENT

# Place names commonly mistaken for organisms.
DROP_LIST_TERMS = {
    "sonoma": {"id": "1535511"},
    "china": {"id": "3034371"},
    "nevada": {"id": "359889"},
    "montana": {"id": "441235"},
}

# Reuse HTTP connections for UniProt lookups.
_UNIPROT_SESSION = requests.Session()
_UNIPROT_SESSION.headers["User-Agent"] = USER_AGENT
_UNIPROT_TAXA_URL = "https://rest.uniprot.org/taxonomy/taxonIds/"
# Taxa asked of UniProt in one request: its largest page.
_UNIPROT_CHUNK_SIZE = 500

# Standardized terms by mention, written by citations and descriptions too.
SPECIES_TERMS = Cache("pubtator_species_terms")
HEALTH_CONDITION_TERMS = Cache("health_condition_terms")
# Species by name, written by descriptions and, until it cached by taxon id, by this stage.
SPECIES_DETAILS = Cache("species_details")
# UniProt's details of a taxon, by its id; a miss is an id UniProt doesn't have.
TAXON_DETAILS = Cache("taxon_details", normalize=False)
# The taxon NCBI lists under a species name; a miss is a name it lists under no taxon, or under several.
TAXON_NAMES = Cache("taxon_names")

_lookup_cache = None


def reset_caches():
    """Drop the process-wide caches so a new upload sees fresh lookup data."""
    global _lookup_cache
    _lookup_cache = None


# ---------------------------------------------------------------------------
# Drop list
# ---------------------------------------------------------------------------
def should_filter_term(term_name, identifier=None):
    """True when a term is a known place name rather than an organism."""
    if not term_name:
        return False

    if term_name.lower().strip() in DROP_LIST_TERMS:
        logger.debug("Filtering term '%s': place name", term_name)
        return True

    if identifier:
        clean_id = str(identifier).split("*")[-1].strip()
        for term_config in DROP_LIST_TERMS.values():
            if term_config["id"] == clean_id:
                logger.debug("Filtering term '%s' by ID %s: place name", term_name, clean_id)
                return True
    return False


# ---------------------------------------------------------------------------
# The PubTator lookup dictionaries
# ---------------------------------------------------------------------------
class AliasLookupDict(dict):
    """A lookup dict that already indexes every alias, so no scan is needed."""

    aliases_indexed = True


def _add_lookup_alias(lookup_dict, alias, item_data):
    if not alias:
        return
    normalized_alias = str(alias).lower().strip()
    if normalized_alias:
        lookup_dict.setdefault(normalized_alias, item_data)


def _build_lookup_dict(rows):
    lookup_dict = AliasLookupDict()
    loaded_items = []

    for original_name, item_data in rows:
        item_data.setdefault("@type", "DefinedTerm")
        if isinstance(item_data.get("curatedBy"), dict):
            item_data["curatedBy"].setdefault("@type", "SoftwareApplication")
        _add_lookup_alias(lookup_dict, original_name, item_data)
        loaded_items.append(item_data)

    for item_data in loaded_items:
        _add_lookup_alias(lookup_dict, item_data.get("name"), item_data)
        _add_lookup_alias(lookup_dict, item_data.get("originalName"), item_data)
        for alternate_name in as_list(item_data.get("alternateName")):
            _add_lookup_alias(lookup_dict, alternate_name, item_data)

    return lookup_dict


def _lookup_dicts():
    """Load (once per upload) the health condition and species lookup dictionaries."""
    global _lookup_cache
    if _lookup_cache is None:
        _lookup_cache = (_build_lookup_dict(HEALTH_CONDITION_TERMS.items()), _build_lookup_dict(SPECIES_TERMS.items()))
        logger.info(
            "Term lookup loaded: %s health conditions, %s species", len(_lookup_cache[0]), len(_lookup_cache[1])
        )
    return _lookup_cache


def lookup_item(original_name, data_dict):
    """Find a standardized term for `original_name` in a lookup dictionary."""
    if not original_name or not data_dict:
        return None

    original_name_lower = original_name.lower().strip()
    if original_name_lower in data_dict:
        return data_dict[original_name_lower]

    if getattr(data_dict, "aliases_indexed", False):
        return None

    for item_data in data_dict.values():
        if "name" in item_data and original_name_lower == item_data["name"].lower().strip():
            return item_data
        for alternate_name in as_list(item_data.get("alternateName")):
            if original_name_lower == alternate_name.lower().strip():
                return item_data
    return None


def _lookup_for(entry, lookup_dict, species):
    """The lookup term for an entry's name, unless the entry gives an identifier the term doesn't have."""
    term = lookup_item(entry.get("name"), lookup_dict)
    if not term or not entry.get("identifier"):
        return term
    if species:
        given = _entry_taxon_id(entry)
        return term if not given or given == normalize_taxon_id(term.get("identifier")) else None
    # A source writes a condition's id as the lookup holds it ("0005148") or with its ontology first ("MONDO:0005148").
    given = str(entry["identifier"]).strip().upper()
    term_id = str(term.get("identifier") or "").strip().upper()
    return term if given in (term_id, f"{term.get('inDefinedTermSet')}:{term_id}".upper()) else None


# ---------------------------------------------------------------------------
# Ontology lookups for health conditions
# ---------------------------------------------------------------------------
ONTOLOGY_URLS = [
    "https://biothings.transltr.io/mondo",
    "https://biothings.transltr.io/hpo",
    "https://biothings.transltr.io/doid",
    "https://biothings.transltr.io/ncit",
]
_ONTOLOGY_URL_BY_PREFIX = {
    "MONDO": "https://biothings.transltr.io/mondo",
    "HP": "https://biothings.transltr.io/hpo",
    "HPO": "https://biothings.transltr.io/hpo",
    "DOID": "https://biothings.transltr.io/doid",
    "NCIT": "https://biothings.transltr.io/ncit",
}
# One lookup can make 16 requests to biothings.transltr.io; a new connection for each costs a TLS
# handshake every time.
_ONTOLOGY_SESSION = requests.Session()
_ONTOLOGY_SESSION.headers["User-Agent"] = USER_AGENT


def _retry_request(url, retries=7):
    """JSON from `url`. Raises requests.RequestException when the service can't be reached or never answers JSON."""
    for _ in range(retries):
        response = _ONTOLOGY_SESSION.get(url, timeout=30)
        try:
            return response.json()
        except json.decoder.JSONDecodeError:
            logger.debug("Retrying...")
    response.raise_for_status()
    raise requests.exceptions.InvalidJSONError(f"No JSON from {url}")


def process_synonyms(synonym_field):
    if isinstance(synonym_field, dict):
        return synonym_field.get("exact", [])
    return [syn.split('"')[1] for syn in synonym_field if "EXACT" in syn]


def create_return_object(hit, alternate_names, original_name):
    ontology, identifier = hit["_id"].split(":")[:2]
    standard_dict = {
        "@type": "DefinedTerm",
        "identifier": identifier,
        "inDefinedTermSet": ontology,
        "isCurated": True,
        "name": hit.get("label") or hit.get("name"),
        "originalName": original_name,
        "url": f"http://purl.obolibrary.org/obo/{ontology}_{identifier}",
        "curatedBy": {
            "@type": "SoftwareApplication",
            "name": "Biothings API",
            "url": "https://biothings.io/",
            "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
        },
    }
    if alternate_names:
        standard_dict["alternateName"] = list(dict.fromkeys(alternate_names))
    return standard_dict


def _handle_response(data, condition, base_url, match_condition=True, match_source="xrefs.mesh"):
    for hit in (data or {}).get("hits", []):
        alternate_names = process_synonyms(hit.get("synonym", {}))
        term_name = hit.get("label") or hit.get("name")
        if not term_name:
            continue
        if not match_condition:
            logger.debug("Found %s via %s in ontology: %s", condition, match_source, base_url.split("/")[-1])
            return create_return_object(hit, alternate_names, condition)
        condition_lower = condition.lower().strip()
        if term_name.lower().strip() == condition_lower or any(
            name.lower().strip() == condition_lower for name in alternate_names
        ):
            logger.debug("Found %s in ontology: %s", condition, base_url.split("/")[-1])
            return create_return_object(hit, alternate_names, condition)
    return None


def _query_condition_identifier(health_condition, ontology_id):
    """Resolve an EXTRACT ontology identifier without an ambiguous text search."""
    ontology_id = str(ontology_id or "").strip()
    if ":" not in ontology_id:
        return None
    prefix, identifier = ontology_id.split(":", 1)
    prefix = prefix.upper()
    base_url = _ONTOLOGY_URL_BY_PREFIX.get(prefix)
    if not base_url or not identifier:
        return None

    canonical_prefix = "HP" if prefix == "HPO" else prefix
    canonical_id = f"{canonical_prefix}:{identifier}"
    try:
        id_query = quote(f'_id:"{canonical_id}"', safe="")
        data = _retry_request(f"{base_url}/query?q={id_query}&limit=1")
        return _handle_response(
            data,
            health_condition,
            base_url,
            match_condition=False,
            match_source=f"ontology id {canonical_id}",
        )
    except requests.RequestException:
        raise
    except Exception as e:
        logger.debug("An error occurred while querying %s by id %s: %s", base_url, canonical_id, e)
    return None


def query_condition(health_condition, mesh_id=None, *, ontology_id=None):
    """Look a health condition up by ontology id or MONDO/HPO/DOID/NCIT text.

    Returns None when nothing matches. Raises requests.RequestException when an ontology API fails.
    """
    logger.debug('Querying for "%s"...', health_condition)
    if ontology_id:
        result = _query_condition_identifier(health_condition, ontology_id)
        if result:
            logger.debug("Found %s using EXTRACT ontology id %s", health_condition, ontology_id)
        else:
            logger.debug("Unable to match %s using EXTRACT ontology id %s", health_condition, ontology_id)
        return result

    for base_url in ONTOLOGY_URLS:
        try:
            if mesh_id:
                data = _retry_request(f'{base_url}/query?q=xrefs.mesh:"{mesh_id}"&limit=1000')
                if result := _handle_response(data, health_condition, base_url, match_condition=False):
                    return result

            for query in (
                f'label:("{health_condition}")',
                f'name:("{health_condition}")',
                f'synonym.exact:"{health_condition}"',
            ):
                data = _retry_request(f"{base_url}/query?q={query}&limit=1000")
                if result := _handle_response(data, health_condition, base_url):
                    return result
        except requests.RequestException:
            raise
        except Exception as e:
            logger.debug("An error occurred while querying %s: %s", base_url, e)
    logger.debug("Unable to find %s", health_condition)
    return None


# ---------------------------------------------------------------------------
# UniProt taxonomy
# ---------------------------------------------------------------------------
def taxon_url_id(value):
    """The NCBI taxon id in a UniProt or NCBI taxonomy URL or an NCBITaxon IRI, else None."""
    match = _TAXON_URL.match(str(value or "").strip())
    return match.group(1) if match else None


def normalize_taxon_id(identifier):
    """Return a numeric NCBI taxonomy id, or None for non-taxon placeholders."""
    if not identifier:
        return None
    candidate = str(identifier).split("*")[-1].strip()
    if candidate.isdigit():
        return candidate
    last_part = candidate.split(":")[-1].strip()
    return last_part if last_part.isdigit() else None


def _taxon_term(original_name, taxon_id, species_info, classify=classify_from_lineage):
    """A DefinedTerm for a taxon from its UniProt taxonomy entry.

    Provenance is the caller's to stamp: this sets no `isCurated`, `curatedBy` or
    `fromEXTRACT`, and leaves `classification` unset when UniProt reports no
    lineage. `lineage` is included so callers can filter on it; drop it before
    the term reaches a record.
    """
    standard_dict = {
        "@type": "DefinedTerm",
        "identifier": taxon_id,
        "inDefinedTermSet": "UniProt",
        "url": f"https://www.uniprot.org/taxonomy/{taxon_id}",
        "originalName": original_name,
    }
    _add_uniprot_names(standard_dict, species_info, original_name)

    if lineage := species_info.get("lineage"):
        standard_dict["classification"] = classify(standard_dict["name"], lineage)
        standard_dict["lineage"] = lineage
    else:
        logger.debug("No lineage found for %s", taxon_id)
    return standard_dict


def _uniprot_entries(taxon_ids):
    """UniProt's taxonomy entries of `taxon_ids`, at most `_UNIPROT_CHUNK_SIZE`. A taxon it doesn't have is left out.

    Raises requests.RequestException when UniProt fails.
    """
    url, params = _UNIPROT_TAXA_URL + ",".join(taxon_ids), {"size": _UNIPROT_CHUNK_SIZE}
    entries = []
    while url:
        response = request("GET", url, session=_UNIPROT_SESSION, params=params)
        entries += response.json()["results"]
        url, params = response.links.get("next", {}).get("url"), None
    return entries


def taxon_details(taxon_ids, follow_merged=True):
    """({taxon id: UniProt details}, the ids UniProt doesn't have) for `taxon_ids`, from `TAXON_DETAILS` or UniProt.

    The details are the term of `_taxon_term`, not curated, without an
    `originalName`, and an infectiousAgent when UniProt gives no lineage to
    classify from. A taxon merged into another has that taxon's details, with
    its id. The taxa of a request that fails, for instance on a rate limit,
    are in neither and aren't stored, so the next batch asks again.
    """
    taxon_ids = set(taxon_ids)
    absent = TAXON_DETAILS.misses(taxon_ids)
    details = TAXON_DETAILS.get_many(taxon_ids - absent)
    # A deleted taxon stored before it was told apart from a live one is named by its id.
    for taxon_id in [taxon_id for taxon_id, term in details.items() if term.get("name") == taxon_id]:
        del details[taxon_id]
        absent.add(taxon_id)
    for chunk in batched(sorted(taxon_ids - absent - details.keys()), _UNIPROT_CHUNK_SIZE):
        try:
            entries = _uniprot_entries(chunk)
        except (requests.RequestException, ValueError, KeyError) as e:
            logger.warning("UniProt lookup of %s taxa failed: %s", len(chunk), e)
            continue
        fetched, merged = {}, {}
        for entry in entries:
            taxon_id = str(entry["taxonId"])
            if entry.get("scientificName"):
                term = _taxon_term(taxon_id, taxon_id, entry)
                del term["originalName"]
                term["isCurated"] = False
                # Nothing to classify from means we cannot call it a host.
                term.setdefault("classification", "infectiousAgent")
                fetched[taxon_id] = term
            # A deleted taxon comes without a name, a merged one with the id of the taxon it now is.
            elif follow_merged and (successor := (entry.get("inactiveReason") or {}).get("mergedTo")):
                merged[taxon_id] = str(successor)
        successors, gone = taxon_details(merged.values(), follow_merged=False) if merged else ({}, set())
        unanswered = set()
        for taxon_id, successor in merged.items():
            if successor in successors:
                fetched[taxon_id] = successors[successor]
            elif successor not in gone:
                unanswered.add(taxon_id)
        missing = set(chunk) - fetched.keys() - unanswered
        TAXON_DETAILS.put_many(fetched)
        TAXON_DETAILS.miss_many(missing)
        details.update(fetched)
        absent |= missing
        logger.info("UniProt taxa: %s asked, %s it doesn't have", len(chunk), len(missing))
    return details, absent


def get_species_details(original_name, identifier):
    """Standardize a species from UniProt, curated by PubTator.

    Used when a PubTator annotation supplies the taxon id. Raises ValueError
    for an identifier that isn't a numeric NCBI taxon id, and LookupError when
    UniProt doesn't have the taxon or couldn't be asked.
    """
    logger.debug("Getting details for %s", original_name)
    if should_filter_term(original_name, identifier):
        logger.debug("Skipping %s: filtered by drop list", original_name)
        return None

    taxon_id = normalize_taxon_id(identifier)
    if not taxon_id:
        raise ValueError(f"Invalid NCBI Taxonomy ID: {identifier}")
    details, _ = taxon_details([taxon_id])
    if taxon_id not in details:
        raise LookupError(f"No UniProt details for taxon {taxon_id}")
    term = dict(details[taxon_id], originalName=original_name)
    if not term.pop("lineage", None):
        # Nothing to classify from: the caller files the term itself.
        term.pop("classification", None)
    term["isCurated"] = True
    term["curatedBy"] = {
        "@type": "SoftwareApplication",
        "name": "PubTator",
        "url": "https://www.ncbi.nlm.nih.gov/research/pubtator/api.html",
        "dateModified": datetime.datetime.now().strftime("%Y-%m-%d"),
    }
    return term


def _add_uniprot_names(standard_dict, species_info, original_name):
    """Fill name, commonName, displayName and alternateName from a UniProt taxon."""
    standard_dict["name"] = species_info.get("scientificName") or original_name

    alternative_names = []
    if common_name := species_info.get("commonName"):
        standard_dict["commonName"] = common_name
        alternative_names.append(common_name)
        standard_dict["displayName"] = f"{common_name} | {standard_dict['name']}"
    else:
        standard_dict["displayName"] = standard_dict["name"]

    alternative_names.extend(species_info.get("otherNames") or [])
    if alternative_names:
        standard_dict["alternateName"] = list(dict.fromkeys(alternative_names))


# ---------------------------------------------------------------------------
# Scanning a batch for terms that still need resolving
# ---------------------------------------------------------------------------
def _name_by_identifier(docs):
    """Name the species entries that give only an NCBI taxon id, from UniProt's details of the taxon."""
    unnamed = {}
    for doc in docs:
        for field in _SPECIES_FIELDS:
            for entry in dict_entries(doc, field):
                if entry.get("name") or "curatedBy" in entry or not entry.get("identifier"):
                    continue
                # UniProt taxonomy only has numeric NCBI tax IDs; anything else (e.g. IPC###, internal codes) is left.
                taxon_id = str(entry["identifier"]).split("*")[-1].strip()
                if _TAXID_RE.match(taxon_id):
                    unnamed.setdefault(taxon_id, []).append(entry)

    details, _ = taxon_details(unnamed)
    for taxon_id in unnamed.keys() & details.keys():
        for entry in unnamed[taxon_id]:
            if not entry.get("originalName"):
                entry["originalName"] = str(entry["identifier"])
            entry["identifier"] = details[taxon_id]["identifier"]
            entry.update(
                {key: value for key, value in details[taxon_id].items() if key != "lineage" and not entry.get(key)}
            )


def _entry_taxon_id(entry):
    """The NCBI taxon id a species entry gives: its identifier, or a taxonomy URL given as its name."""
    return normalize_taxon_id(entry.get("identifier")) or taxon_url_id(entry.get("name"))


def _scan_doc(doc, species_dict, unstandardized):
    """Name any identifier-only entries, and collect species we still have to resolve."""
    for field in _TERM_FIELDS:
        for entry in as_list(doc.get(field)):
            if not isinstance(entry, dict):
                continue
            if "curatedBy" in entry:
                continue

            name = entry.get("name")
            if not name:
                logger.debug("Skipping %s entry without resolvable name: %s", field, entry)
                continue

            if field not in _SPECIES_FIELDS or "inDefinedTermSet" in entry:
                continue
            if should_filter_term(name, entry.get("identifier")):
                continue
            if _lookup_for(entry, species_dict, species=True):
                continue

            if key := name.lower().strip():
                unstandardized.setdefault((key, _entry_taxon_id(entry)), name)


# ---------------------------------------------------------------------------
# Resolving species the lookup DB doesn't know
# ---------------------------------------------------------------------------
def _name_key(name):
    """A species name as sent to MyTaxon, compared with NCBI's names and cached: lower case, single spaces."""
    return " ".join(str(name).lower().split())


def _influenza_names(name):
    """NCBI's names for the influenza subtype or type in a label that isn't one of its names."""
    if _FLU_MIXED.search(name):
        return []
    subtypes = set(_FLU_SUBTYPE.findall(name))
    if len(subtypes) == 1:
        return [f"{subtypes.pop()} subtype", "influenza a virus"]
    if not subtypes and (match := _FLU_TYPE.search(name)):
        return [f"influenza {match.group(1) or match.group(2)} virus"]
    return []


def _name_candidates(name):
    """[(text a taxon may be listed under, the words of the name beside it, whether NCBI is asked)], in the order tried.

    The name as given; then without quotes around it, with underscores as
    spaces and without a taxon id before a "|"; then without the qualifiers
    after it ("Homo sapiens (human)", "Bos taurus|9913"); then the name it
    starts with, longest first ("Klebsiella pneumoniae ARLG-3530"); then the
    name it ends with, which only the taxon cached for the name is tried
    under ("avirulent line of rice blast fungus"); then NCBI's name for an
    influenza subtype or type ("Influenza A H3N2" is "H3N2 subtype").
    """
    given = _name_key(name)
    plain = _name_key(_LEADING_ID.sub("", _QUOTED.sub(r"\2", given).replace("_", " ").strip()))
    whole = [given, plain]
    while (shorter := _TRAILING_QUALIFIER.sub("", whole[-1])) != whole[-1]:
        whole.append(shorter)
    words = plain.split()
    sizes = range(min(len(words) - 1, _MAX_LEADING_WORDS), 1, -1)
    candidates = [(text, [], True) for text in dict.fromkeys(whole)]
    candidates += [(" ".join(words[:size]), words[size:], True) for size in sizes]
    candidates += [(" ".join(words[-size:]), words[:-size], False) for size in sizes]
    candidates += [(text, [], True) for text in _influenza_names(plain)]
    return [candidate for candidate in candidates if candidate[0] and len(candidate[0]) <= _MAX_NAME_LENGTH]


def _only_qualify(words):
    """True when the words beside an organism name only qualify it: a strain, an isolate, a sample label."""
    text = " ".join(words)
    if _MIXTURE.search(text):
        return False
    tokens = _TOKEN.findall(text)
    return not _OTHER_THING.intersection(tokens) and not any(_VIRUS_WORD.search(token) for token in tokens)


def _is_name(label, text):
    """True when an NCBI name is `text`, or `text` with the author citation NCBI keeps it under."""
    label = " ".join(str(label).split())
    lowered = label.lower()
    return lowered == text or (lowered.startswith(text + " ") and bool(_AUTHORITY.match(label[len(text) + 1 :])))


def _compact(text):
    """`text` as compared with the names of the taxon cached for a name: its letters and digits."""
    return "".join(_TOKEN.findall(str(text).lower()))


def _own_names(row, name):
    """The names of the taxon in a `SPECIES_DETAILS` row, compacted, each also without its trailing qualifiers.

    Left out is a name that only repeats `name`: all the row of a deleted
    taxon has, and NCBI would list a real one.
    """
    names = set()
    for label in term_labels(row):
        label = " ".join(str(label).split())
        while label.lower() != name:
            names.add(_compact(label))
            if (shorter := _TRAILING_QUALIFIER.sub("", label)) == label:
                break
            label = shorter
    names.discard("")
    return names


def _ask_mytaxon(texts, fields, whole, hits=_MYTAXON_HITS):
    """{text: {taxon id: rank}} for the `texts` MyTaxon answered: the taxa with a name in `fields` equal to the text.

    `fields` is {field: rank of its names}, best first. `whole` matches the
    fields whole. Otherwise a hit only shares the text's words, and `hits` of
    them may not be all: the taxon with the name can lie beyond, or a second
    one ("R. norvegicus" is a bramble, Rubus norvegicus, in the first 30 hits
    and also the rat in all of them). Such a text is asked again for
    `_MYTAXON_MAX_HITS`, and has no taxa if those aren't all either.

    Raises requests.RequestException when MyTaxon fails.
    """
    if not texts:
        return {}
    rows = request_json(
        "POST",
        MYTAXON_QUERY_URL,
        session=_MYTAXON_SESSION,
        json={
            "q": list(texts),
            "scopes": [f"{field}.raw" if whole else field for field in fields],
            "fields": list(fields),
            "size": hits,
        },
    )
    if not isinstance(rows, list):
        raise requests.exceptions.InvalidJSONError(f"MyTaxon answered {type(rows).__name__}, not a list of hits")

    listed = {}
    counts = Counter()
    for row in rows:
        text = row["query"]
        taxa = listed.setdefault(text, {})
        if row.get("notfound"):
            continue
        counts[text] += 1
        if (taxon_id := str(row["_id"])) in PLACEHOLDER_TAXA:
            continue
        for field, rank in fields.items():
            if any(_is_name(label, text) for label in as_list(row.get(field))):
                taxa.setdefault(taxon_id, rank)
                break

    if not whole:
        cut_off = sorted(text for text, count in counts.items() if count >= hits)
        for text in cut_off:
            del listed[text]
        if hits >= _MYTAXON_MAX_HITS:
            listed.update({text: {} for text in cut_off})
        else:
            for chunk in batched(cut_off, _MYTAXON_MAX_HITS_CHUNK_SIZE):
                listed.update(_ask_mytaxon(chunk, fields, whole, _MYTAXON_MAX_HITS))
    return listed


def _taxa_named(texts):
    """{text: {taxon id: rank}} for the `texts` MyTaxon answered: the NCBI taxa listed under each.

    Rank 0: the text is the taxon's scientific name, 1: its common name, 2:
    another of its names. The scientific and common names are asked apart from
    the others: asked together, the many strains that share a species' words
    push the species itself out of the hits ("Bacillus cereus").

    A text MyTaxon didn't answer for is left out.
    """
    listed = {}
    try:
        for chunk in batched(sorted(texts), _MYTAXON_CHUNK_SIZE):
            named = _ask_mytaxon(chunk, _NAME_FIELDS, whole=True)
            unnamed = [text for text in chunk if text in named and not named[text]]
            listed.update({text: taxa for text, taxa in named.items() if taxa})
            listed.update(_ask_mytaxon(unnamed, _SYNONYM_FIELDS, whole=False))
    except (requests.RequestException, ValueError, KeyError) as e:
        logger.error("MyTaxon name lookup failed: %s", e)
    return listed


def _named_taxon(name, listed, row=None):
    """The taxon `name` stands for, as {"identifier", "matched"}; None when no taxon, or more than one.

    The first candidate text a taxon is listed under decides. It names a
    taxon when it is one taxon's scientific name; or else one taxon's common
    name; or else one taxon's other name. A name that only starts with it must
    go on with nothing but qualifiers (`_only_qualify`).

    `row` is the `SPECIES_DETAILS` row of the name, the taxon it was resolved
    to before. That taxon stands where NCBI lists nothing under a text and the
    text is one of the taxon's own names, punctuation aside, and where NCBI
    lists several taxa under a text and it is one of them. So a match made
    before is kept when the taxon's names bear it out, and replaced when a
    longer part of the name, or the same part, is another taxon's name.

    Raises LookupError when MyTaxon didn't answer for a text the decision needs.
    """
    before = str(row.get("identifier")) if row else None
    own_names = _own_names(row, name) if row else ()
    for text, beside, asked in _name_candidates(name):
        taxa = listed[text] if asked else {}
        if not taxa and _compact(text) in own_names:
            taxa = {before: 3}
        if not taxa:
            continue
        best = min(taxa.values())
        ranked_first = [taxon_id for taxon_id, rank in taxa.items() if rank == best]
        taxon_id = ranked_first[0] if len(ranked_first) == 1 else before if before in ranked_first else None
        if taxon_id and _only_qualify(beside):
            return {"identifier": taxon_id, "matched": text}
        return None
    return None


def _taxa_by_name(names, rows):
    """({name: taxon id} for the `names` that stand for one taxon, how many of them MyTaxon was asked).

    From `TAXON_NAMES`, or MyTaxon for the names not in it; `rows` are the
    names' `SPECIES_DETAILS` rows (`_named_taxon`). A name MyTaxon didn't
    answer for isn't stored, so the next batch asks again.
    """
    named = TAXON_NAMES.get_many(names)
    asked = names - named.keys() - TAXON_NAMES.misses(names)
    if asked:
        listed = _taxa_named({text for name in asked for text, _, ask in _name_candidates(name) if ask})
        found, unlisted = {}, []
        for name in asked:
            try:
                taxon = _named_taxon(name, listed, rows.get(name))
            except LookupError:
                continue
            if taxon:
                found[name] = taxon
            else:
                unlisted.append(name)
        TAXON_NAMES.put_many(found)
        TAXON_NAMES.miss_many(unlisted)
        named.update(found)
    return {name: taxon["identifier"] for name, taxon in named.items()}, len(asked)


def _add_details(taxa, name_rows, resolved):
    """Add the details of `{entry: taxon id}` to `resolved`. Returns the entries whose taxon id UniProt doesn't have.

    `name_rows` are the `SPECIES_DETAILS` rows of the entries' names. This
    stage wrote them before it cached by taxon id, also from text2term's closest
    match to the name, so a row is used only as the details of the same taxon.
    """
    for entry, taxon_id in taxa.items():
        row = name_rows.get(entry[0])
        if row and str(row.get("identifier")) == taxon_id:
            resolved[entry] = row
    details, absent = taxon_details(taxon_id for entry, taxon_id in taxa.items() if entry not in resolved)
    resolved.update(
        {entry: details[taxon_id] for entry, taxon_id in taxa.items() if entry not in resolved and taxon_id in details}
    )
    return {entry for entry, taxon_id in taxa.items() if taxon_id in absent}


def _resolve_species(unstandardized):
    """Resolve `{(name key, taxon id or None): name}` into `{(name key, taxon id or None): standardized term}`.

    An entry's taxon is the one whose id its record gives. Without an id, or
    with one UniProt doesn't have, it is the taxon NCBI lists under the name.
    An entry whose id UniProt couldn't be asked about, because of a rate limit
    or an outage, is left as it is and not resolved by its name instead.
    """
    if not unstandardized:
        return {}

    name_rows = SPECIES_DETAILS.get_many({key for key, _ in unstandardized})
    resolved = {}

    with_id = {entry: entry[1] for entry in unstandardized if entry[1]}
    absent = _add_details(with_id, name_rows, resolved)
    by_id = len(resolved)

    names = {entry: _name_key(unstandardized[entry]) for entry in unstandardized if not entry[1] or entry in absent}
    rows = {name: name_rows[entry[0]] for entry, name in names.items() if entry[0] in name_rows}
    named, asked = _taxa_by_name(set(names.values()), rows)
    _add_details({entry: named[name] for entry, name in names.items() if name in named}, name_rows, resolved)

    logger.info(
        "Species resolution: %s unstandardized, %s resolved by taxon id, %s by name; %s names asked of MyTaxon",
        len(unstandardized),
        by_id,
        len(resolved) - by_id,
        asked,
    )
    return resolved


def _apply_resolved_species(doc, resolved):
    """Replace a record's unstandardized species/infectiousAgent with resolved terms."""
    entries = [
        (field, entry) for field in _SPECIES_FIELDS for entry in as_list(doc.get(field)) if isinstance(entry, dict)
    ]
    if not any(
        "inDefinedTermSet" not in entry and "curatedBy" not in entry and "name" in entry for _, entry in entries
    ):
        return

    new_species = []
    new_infectious_agents = []
    seen_identifiers = set()

    for original_field, entry in entries:
        name = entry.get("name")
        if not name:
            continue

        term = entry
        if "inDefinedTermSet" not in entry and "curatedBy" not in entry:
            standardized = resolved.get((name.lower().strip(), _entry_taxon_id(entry)))
            if standardized is None:
                # Nothing resolved this name; leave it where the source put it.
                (new_infectious_agents if original_field == "infectiousAgent" else new_species).append(entry)
                continue
            term = standardized.copy()
            term.pop("lineage", None)
            term["originalName"] = name

        identifier = term.get("identifier")
        if identifier and identifier in seen_identifiers:
            continue
        if identifier:
            seen_identifiers.add(identifier)

        if term is entry:
            is_agent = original_field == "infectiousAgent" or term.get("classification") == "infectiousAgent"
        else:
            is_agent = term.get("classification") == "infectiousAgent"
        (new_infectious_agents if is_agent else new_species).append(term)

    if new_species:
        doc["species"] = new_species
    else:
        doc.pop("species", None)
    if new_infectious_agents:
        doc["infectiousAgent"] = new_infectious_agents
    else:
        doc.pop("infectiousAgent", None)


# ---------------------------------------------------------------------------
# Applying the lookup dictionaries to a record
# ---------------------------------------------------------------------------
def _standardize_section(section, lookup_dict, is_species_section=False):
    new_section = []
    for original_obj in section:
        if not isinstance(original_obj, dict):
            logger.error("Invalid object: %s", original_obj)
            continue
        if any(key in original_obj for key in _STANDARDIZED_FLAGS):
            original_obj.setdefault("@type", "DefinedTerm")
            if isinstance(original_obj.get("curatedBy"), dict):
                original_obj["curatedBy"].setdefault("@type", "SoftwareApplication")
            new_section.append(original_obj)
            continue

        original_name = original_obj.get("name")
        if not original_name:
            new_section.append(original_obj)
            continue

        if is_species_section and should_filter_term(original_name, original_obj.get("identifier")):
            logger.debug("Filtering out '%s' from species section", original_name)
            continue

        new_obj = _lookup_for(original_obj, lookup_dict, species=is_species_section)
        if not new_obj:
            new_section.append(original_obj)
            continue

        if is_species_section:
            if original_obj.get("classification") and not new_obj.get("classification"):
                new_obj = new_obj.copy()
                new_obj["classification"] = original_obj["classification"]
            if should_filter_term(new_obj.get("name"), new_obj.get("identifier")):
                logger.debug("Filtering out retrieved '%s'", new_obj.get("name"))
                continue
        new_section.append(new_obj)
    return new_section


def _dedupe_by_identifier(entries):
    """Drop repeated terms: same identifier, or same name for terms without one."""
    seen = set()
    unique = []
    for entry in entries:
        if not entry:
            continue
        if identifier := entry.get("identifier"):
            key = ("identifier", identifier)
        else:
            key = ("name", (entry.get("name") or "").lower().strip())
        if key not in seen:
            seen.add(key)
            unique.append(entry)
    return unique


def standardize_doc_terms(doc, hc_dict, species_dict):
    """Standardize one record's species, infectiousAgent and healthCondition.

    A term is filed by its classification; a term without one stays in the
    field the source put it in.
    """
    health_conditions = _standardize_section(as_list(doc.get("healthCondition")), hc_dict)
    infectious_agents = []
    species = []
    for field in _SPECIES_FIELDS:
        for item in _standardize_section(as_list(doc.get(field)), species_dict, is_species_section=True):
            if classification := item.get("classification"):
                is_agent = classification == "infectiousAgent"
            else:
                is_agent = field == "infectiousAgent"
            (infectious_agents if is_agent else species).append(item)

    # A species reclassified as an infectiousAgent must not stay in both fields.
    converted_names = {
        name.lower().strip()
        for agent in infectious_agents
        for name in (agent.get("originalName"), agent.get("name"))
        if name
    }
    species = [item for item in species if (item.get("name") or "").lower().strip() not in converted_names]

    if health_conditions := _dedupe_by_identifier(health_conditions):
        doc["healthCondition"] = health_conditions
    if species := _dedupe_by_identifier(species):
        doc["species"] = species
    else:
        doc.pop("species", None)
    if infectious_agents := _dedupe_by_identifier(infectious_agents):
        doc["infectiousAgent"] = infectious_agents
    else:
        doc.pop("infectiousAgent", None)

    return doc


# ---------------------------------------------------------------------------
# The pipeline stage
# ---------------------------------------------------------------------------
def standardize_terms(docs, source=None):
    """Standardize the species, infectiousAgent and healthCondition of one batch."""

    docs = list(docs)
    hc_dict, species_dict = _lookup_dicts()
    _name_by_identifier(docs)

    unstandardized = {}
    for doc in docs:
        _scan_doc(doc, species_dict, unstandardized)

    resolved = _resolve_species(unstandardized)

    for doc in docs:
        standardize_doc_terms(doc, hc_dict, species_dict)
        if resolved:
            _apply_resolved_species(doc, resolved)
        yield doc
