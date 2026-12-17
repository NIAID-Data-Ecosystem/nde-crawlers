#!/usr/bin/env python3
"""
BV-BRC DataCollection crawler for the NIAID Data Ecosystem.

Groups Bacterial and Viral Bioinformatics Resource Center genome records
by species-level NCBI Taxonomy ID and generates one DataCollection record
per organism. Influenza A genomes are grouped by subtype instead. An
organism's surveillance, serology, sequence feature and antimicrobial
resistance phenotype records each make a DataCollection of their own.

Data source
-----------
Bulk genome metadata is downloaded from the BV-BRC FTPS server:
    ftps://ftp.bv-brc.org/RELEASE_NOTES/bacteria/genome_metadata
    ftps://ftp.bv-brc.org/RELEASE_NOTES/bacteria/genome_summary
    ftps://ftp.bv-brc.org/RELEASE_NOTES/bacteria/genome_lineage
    ftps://ftp.bv-brc.org/RELEASE_NOTES/viruses/genome_metadata
    ftps://ftp.bv-brc.org/RELEASE_NOTES/viruses/genome_summary
    ftps://ftp.bv-brc.org/RELEASE_NOTES/viruses/genome_lineage

Taxon names and species-level roll-ups are resolved from genome_lineage.

The other record types are counted per taxon by the BV-BRC data API, one
request for each type. The release files have none of them but the AMR
phenotypes measured in a laboratory (bacteria/PATRIC_genomes_AMR.txt):
    https://www.bv-brc.org/api/surveillance/
    https://www.bv-brc.org/api/serology/
    https://www.bv-brc.org/api/sequence_feature/
    https://www.bv-brc.org/api/genome_amr/
"""

import copy
import datetime as dt
import json
import logging
import os
import re
import sqlite3
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict
from ftplib import FTP, FTP_TLS
from typing import Any, Optional

from sql_database import NDEDatabase

logging.basicConfig(
    format="%(asctime)s %(levelname)-8s %(name)s %(message)s",
    level=logging.INFO,
    datefmt="%Y-%m-%d %H:%M:%S",
)
logger = logging.getLogger("nde-logger")

# ---------------------------------------------------------------------------
# API endpoints
# ---------------------------------------------------------------------------

API_BASE = "https://www.bv-brc.org/api"

# End-user URL (used as the DataCollection url)
BVBRC_VIEW_URL_TEMPLATE = (
    "https://www.bv-brc.org/view/Taxonomy/{code}#view_tab=genomes"
)

# API version URL
API_VERSION_URL = f"{API_BASE}/"

# ---------------------------------------------------------------------------
# FTP configuration
# ---------------------------------------------------------------------------

FTP_HOST = "ftp.bv-brc.org"
FTP_USER = "anonymous"
FTP_PASS = "guest"
BULK_RELEASE_DIRS = ("RELEASE_NOTES/bacteria", "RELEASE_NOTES/viruses")
GENOME_METADATA_PATHS = tuple(
    f"{release_dir}/genome_metadata" for release_dir in BULK_RELEASE_DIRS
)
GENOME_SUMMARY_PATHS = tuple(
    f"{release_dir}/genome_summary" for release_dir in BULK_RELEASE_DIRS
)
GENOME_LINEAGE_PATHS = tuple(
    f"{release_dir}/genome_lineage" for release_dir in BULK_RELEASE_DIRS
)

# genome_metadata column indices (0-based)
META_GENOME_ID = 0
META_TAXON_ID = 3
META_SEROVAR = 6
META_COMPLETION_DATE = 13
META_COLLECTION_DATE = 37
META_ISOLATION_COUNTRY = 38
META_HOST_NAME = 45
META_DISEASE = 63

# genome_summary column indices (0-based)
SUMMARY_GENOME_ID = 0
SUMMARY_TAXON_ID = 2
SUMMARY_DATE_MODIFIED = 19

# genome_lineage column indices (0-based)
LINEAGE_TAXON_ID = 2
LINEAGE_SPECIES = 9
LINEAGE_LINEAGE_IDS = 10
LINEAGE_LINEAGE_NAMES = 11
LINEAGE_MIN_COLS = 12

# ---------------------------------------------------------------------------
# Curated / static metadata
# ---------------------------------------------------------------------------


_DDE_CURATED_BY = {
    "name": "Data Discovery Engine",
    "url": "https://discovery.biothings.io/",
    "dateModified": "2026-01-03",
}

ABOUT_DEFINED_TERM = {
    "@type": "DefinedTerm",
    "description": "Subclass of BioChemEntity",
    "displayName": "Genome",
    "name": "Genome",
    "url": "http://purl.obolibrary.org/obo/NCIT_C16629",
}

MEASUREMENT_TECHNIQUE = [
    {
        "@type": "DefinedTerm",
        "inDefinedTermSet": "NCIT",
        "isCurated": True,
        "name": "Curation",
        "url": "http://purl.obolibrary.org/obo/NCIT_C48292",
    },
    {
        "@type": "DefinedTerm",
        "inDefinedTermSet": "EDAM",
        "isCurated": True,
        "name": "Annotation",
        "url": "http://edamontology.org/operation_0226",
    },
]

VARIABLE_MEASURED = [
    {
        "@type": "DefinedTerm",
        "inDefinedTermSet": "EFO",
        "isCurated": True,
        "name": "genomic measurement",
        "url": "http://www.ebi.ac.uk/efo/EFO_0004554",
    },
]

TOPIC_CATEGORY = [
    {
        "@type": "DefinedTerm",
        "name": "Genomics",
        "identifier": "topic_0622",
        "url": "http://edamontology.org/topic_0622",
        "inDefinedTermSet": "EDAM",
    },
    {
        "@type": "DefinedTerm",
        "name": "Computational biology",
        "identifier": "topic_2259",
        "url": "http://edamontology.org/topic_2259",
        "inDefinedTermSet": "EDAM",
    },
    {
        "@type": "DefinedTerm",
        "name": "Bioinformatics",
        "identifier": "topic_0091",
        "url": "http://edamontology.org/topic_0091",
        "inDefinedTermSet": "EDAM",
    },
]

ENCODING_FORMAT = [
    {
        "@type": "DefinedTerm",
        "name": "JSON",
        "url": "http://edamontology.org/format_3464",
        "inDefinedTermSet": "EDAM",
    },
    {
        "@type": "DefinedTerm",
        "name": "TSV",
        "url": "http://edamontology.org/format_3475",
        "inDefinedTermSet": "EDAM",
    },
    {
        "@type": "DefinedTerm",
        "name": "CSV",
        "url": "http://edamontology.org/format_3752",
        "inDefinedTermSet": "EDAM",
    },
]

HOWTO_STEPS = [
    (
        "Step 1: Download bulk genome data from the BV-BRC FTPS server "
        "(ftps://ftp.bv-brc.org/RELEASE_NOTES/bacteria/ and "
        "ftps://ftp.bv-brc.org/RELEASE_NOTES/viruses/). Stream and "
        "aggregate three tab-separated files: 'genome_metadata' for per-taxon "
        "genome counts, isolation countries, host organisms, diseases, "
        "collection dates, earliest completion dates, and the subtype "
        "('serovar') of influenza A genomes; "
        "'genome_summary' for the latest date_modified per taxon; and "
        "'genome_lineage' for species names and species-level taxon grouping."
    ),
    (
        "Step 2: Parse the aggregated records to generate an organism-"
        "specific DataCollection per species-level NCBI Taxonomy ID. "
        "Influenza A genomes are grouped by subtype, such as H1N1, instead; "
        "those without one subtype stay in the species-level "
        "DataCollection. A group of fewer than 5 genomes gets no "
        "DataCollection. Use "
        "the latest "
        "'date_modified' from genome_summary for 'dateModified' and "
        "the earliest 'completion_date' from genome_metadata for "
        "'dateCreated'. Generate 'temporalCoverage' from the "
        "'collection_date' values across all records for that organism. "
        "Use the count of genome records for 'collectionSize'. Generate "
        "the values for 'species', 'infectiousAgent', 'url', 'name', "
        "and 'description' properties based on the information "
        "retrieved for the NCBI taxonomy code and any templated text. "
        "Leave the hosts of a bacteriophage, which are bacteria, out of "
        "'species'."
    ),
    (
        "Step 3. Fill in manually curated fields from the BV-BRC "
        "resource catalog record such as 'measurementTechnique', "
        "'variableMeasured', 'topicCategory', 'conditionsOfAccess', "
        "'usageInfo'."
    ),
]

# The same for the record types the data API counts; {data_type} is filled
# in for each type.
API_HOWTO_STEPS = [
    (
        "Step 1: Ask the BV-BRC data API "
        "(https://www.bv-brc.org/api/{data_type}/) for the number of records "
        "per NCBI Taxonomy ID, with their earliest 'date_inserted' and "
        "latest 'date_modified' and, where the records have them, their "
        "hosts, collection countries and collection dates."
    ),
    (
        "Step 2: Generate a DataCollection per organism from these counts: "
        "the species-level NCBI Taxonomy ID of the BV-BRC genome "
        "collections or, for sequence features, the virus BV-BRC defines "
        "them for. A group of fewer than 5 records gets no DataCollection. "
        "Use the latest 'date_modified' for 'dateModified', the earliest "
        "'date_inserted' for 'dateCreated' and the count of records for "
        "'collectionSize'. Generate the values for 'species', "
        "'infectiousAgent', 'spatialCoverage', 'temporalCoverage', 'url', "
        "'name', and 'description' properties based on the information "
        "retrieved for the NCBI taxonomy code and any templated text."
    ),
    (
        "Step 3. Fill in manually curated fields from the BV-BRC "
        "resource catalog record such as 'conditionsOfAccess', 'usageInfo'."
    ),
]

# `about` terms for the other record types, as NDE's resource catalogs
# carry them.
SAMPLE_TERM = {
    "@type": "DefinedTerm",
    "description": "Not distinct from Specimen as a schema",
    "displayName": "Sample",
    "name": "Sample",
    "url": "http://www.w3.org/ns/sosa/Sample",
}

GENE_VARIANT_TERM = {
    "@type": "DefinedTerm",
    "description": "Subclass of Gene",
    "displayName": "Gene Variant",
    "name": "GeneVariant",
    "url": "http://purl.obolibrary.org/obo/NCIT_C97927",
}

PHENOTYPE_TERM = {
    "@type": "DefinedTerm",
    "description": (
        "For the schema, consider https://bioschemas.org/types/Phenotype"
    ),
    "displayName": "Phenotype",
    "name": "Phenotype",
    "url": "http://purl.obolibrary.org/obo/NCIT_C16977",
}

# What sets the kinds of collection apart: the wording, the view on
# bv-brc.org and, for the kinds the data API counts, what its request reads.
# `query` selects a taxon's records in the API, `values` are the fields
# whose values a collection lists.
COLLECTION_TYPES = {
    "genome": {
        "label": "genomes",
        "unit": "Genomes",
        "about": ABOUT_DEFINED_TERM,
        "url": BVBRC_VIEW_URL_TEMPLATE,
    },
    # A surveillance or serology record lists its taxon's whole lineage.
    "surveillance": {
        "label": "surveillance records",
        "unit": "Surveillance Records",
        "about": SAMPLE_TERM,
        "url": (
            "https://www.bv-brc.org/view/SurveillanceList/"
            "?eq(taxon_lineage_ids,{code})"
        ),
        "data_type": "surveillance",
        "query": "eq(taxon_lineage_ids,{code})",
        "taxon_field": "taxon_lineage_ids",
        "values": {
            "hosts": "host_species",
            "countries": "collection_country",
        },
        "date_field": "collection_date",
    },
    # The curators asked for the program behind the serology records, which
    # is part of the contributing institution's name (issue #352).
    "serology": {
        "label": "serology records",
        "unit": "Serology Records",
        "about": SAMPLE_TERM,
        "url": (
            "https://www.bv-brc.org/view/SerologyList/"
            "?eq(taxon_lineage_ids,{code})"
        ),
        "data_type": "serology",
        "query": "eq(taxon_lineage_ids,{code})",
        "taxon_field": "taxon_lineage_ids",
        "values": {
            "hosts": "host_species",
            "countries": "collection_country",
            "organizations": "contributing_institution",
        },
        "date_field": "collection_date",
    },
    # BV-BRC defines sequence features for a few viruses, each at the taxon
    # it chose (a genus for Ebola), so these keep that taxon and its name.
    "sfvt": {
        "label": "sequence feature variant types",
        "unit": "Sequence Features",
        "about": GENE_VARIANT_TERM,
        "url": "https://www.bv-brc.org/view/Taxonomy/{code}#view_tab=sfvt",
        "data_type": "sequence_feature",
        "query": "eq(taxon_id,{code})",
        "taxon_field": "taxon_id",
        "own_taxa": True,
    },
    # bv-brc.org has the AMR tab on a bacterium's page only, and a few
    # phenotypes belong to genomes filed under a phage.
    "amr": {
        "label": "antimicrobial resistance phenotypes",
        "unit": "AMR Phenotypes",
        "about": PHENOTYPE_TERM,
        "url": "https://www.bv-brc.org/view/Taxonomy/{code}#view_tab=amr",
        "data_type": "genome_amr",
        "query": "eq(genome_id,*)&genome(eq(taxon_lineage_ids,{code}))",
        "taxon_field": "taxon_id",
        "within": "Bacteria",
    },
}

MAX_RETRIES = 3
RETRY_BACKOFF = 10  # seconds, doubled each retry

# Curator rules for the collections (issue #352).
# A collection of fewer records than this is left out.
MIN_COLLECTION_SIZE = 5
# A description names its countries or hosts only up to this many of them.
MAX_NAMES_IN_DESCRIPTION = 3
# A taxon with one of these in its lineage is a bacteriophage, like one with
# "phage" in its name. Only where the word ends there: Treponema phagedenis
# is a bacterium.
PHAGE_LINEAGE_NAMES = frozenset({
    "Caudoviricetes",
    "Microviridae",
    "Inoviridae",
    "Leviviricetes",
    "Cystoviridae",
    "Tectiviridae",
    "Corticoviridae",
})
PHAGE_NAME = re.compile(r"phages?(?![a-z])", re.IGNORECASE)
# Influenza A genomes are grouped by subtype. genome_metadata gives it in the
# serovar column, also as "H1N1pdm09" or "H3N2v"; the lineage goes through
# NCBI's taxon for the subtype ("H1N1 subtype") for fewer than half of them.
INFLUENZA_A_GENUS = "Alphainfluenzavirus"
INFLUENZA_SUBTYPE = re.compile(r"H(\d+)N(\d+)(?:pdm09|v)?", re.IGNORECASE)
SUBTYPE_TAXON_SUFFIX = " subtype"
# What the records give for no country or no host, whole or as the start of
# a longer note ("not available: not collected"). A sample taken from the
# environment ("ENV", "Environmental surface", "Enviornment") has no host
# either.
PLACEHOLDER_VALUES = frozenset({"none", "unknown", "u", "na", "n/a", "missing", "env"})
PLACEHOLDER_STARTS = ("not ", "envi")
# The program a contributing institution of the serology records is tagged
# with, as in "St. Jude Children's Research Hospital-CEIRS2"; the digit is
# the contract period.
PROGRAM_TAG = re.compile(r"-(CEIRS)\d*\b")
PROGRAMS = {
    "CEIRS": {
        "@type": "Organization",
        "name": "CEIRS",
        "alternateName": [
            "Centers of Excellence for Influenza Research and Surveillance",
        ],
    },
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _fetch_json(
    url: str,
    timeout: int = 120,
    retries: int = MAX_RETRIES,
    form: Optional[dict[str, str]] = None,
) -> Any:
    """Fetch a URL and return parsed JSON, with retry on timeout.

    `form` is posted as a Solr query, which the data API answers in Solr's
    JSON: its RQL queries can't give a date range per taxon.
    """
    headers = {"User-Agent": "nde-bvbrc-crawler/0.1"}
    data = None
    if form is not None:
        data = urllib.parse.urlencode(form).encode()
        headers["Accept"] = "application/solr+json"
        headers["Content-Type"] = "application/solrquery+x-www-form-urlencoded"
    last_exc: Optional[Exception] = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, data=data, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read())
        except Exception as exc:
            last_exc = exc
            if attempt < retries:
                wait = RETRY_BACKOFF * (2 ** (attempt - 1))
                logger.warning(
                    "Attempt %d/%d failed for %s: %s — retrying in %ds",
                    attempt, retries, url[:120], exc, wait,
                )
                time.sleep(wait)
    raise last_exc  # type: ignore[misc]


def _parse_datetime(value: Optional[str]) -> Optional[dt.datetime]:
    if not value:
        return None
    v = value.strip()
    if not v:
        return None
    try:
        if v.endswith("Z"):
            v = v[:-1] + "+00:00"
        parsed = dt.datetime.fromisoformat(v)
        if parsed.tzinfo is None:
            return parsed.replace(tzinfo=dt.timezone.utc)
        return parsed.astimezone(dt.timezone.utc)
    except Exception:
        return None


def _iso_date(value: Optional[dt.datetime]) -> Optional[str]:
    if value is None:
        return None
    return value.date().isoformat()


def _make_record_id(
    code: str,
    kind: str = "genome",
    subtype: Optional[str] = None,
) -> str:
    record_id = f"bvbrc_{kind}_{code}"
    if subtype:
        record_id += f"_{subtype.lower()}"
    return record_id


def _is_placeholder(value: str) -> bool:
    """Whether a country or host value names none, such as "Unknown" or "Env"."""
    name = value.strip().lower().replace("_", " ")
    return name in PLACEHOLDER_VALUES or name.startswith(PLACEHOLDER_STARTS)


def _influenza_subtype(value: str) -> Optional[str]:
    """Return the influenza A subtype `value` stands for, such as "H1N1"."""
    match = INFLUENZA_SUBTYPE.fullmatch(value.strip())
    if not match:
        return None
    return f"H{int(match.group(1))}N{int(match.group(2))}"


def _fetch_api_version() -> str:
    """Retrieve the BV-BRC API version string from the HTML landing page."""
    try:
        req = urllib.request.Request(
            API_VERSION_URL,
            headers={"User-Agent": "nde-bvbrc-crawler/0.1"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            text = resp.read().decode("utf-8", errors="replace")
        # The page contains: <div>Version: 1.9.2</div>
        match = re.search(r"Version:\s*([\d.]+)", text)
        return match.group(1) if match else ""
    except Exception as exc:
        logger.warning("Could not fetch API version: %s", exc)
        return ""


# ---------------------------------------------------------------------------
# FTP bulk download and local aggregation
# ---------------------------------------------------------------------------


def _connect_ftp() -> FTP_TLS:
    """Open an encrypted FTPS connection to BV-BRC.

    Uses a custom FTP_TLS subclass that reuses the control channel's TLS
    session on data connections — required by BV-BRC's FTPS server.
    """

    class _SessionReuseFTP(FTP_TLS):
        """FTP_TLS that reuses the control TLS session on data channels."""

        def ntransfercmd(self, cmd, rest=None):
            conn, size = FTP.ntransfercmd(self, cmd, rest)
            if self._prot_p:
                conn = self.context.wrap_socket(
                    conn, server_hostname=self.host,
                    session=self.sock.session,
                )
            return conn, size

    ftp = _SessionReuseFTP()
    ftp.connect(FTP_HOST, 21, timeout=300)
    ftp.login(FTP_USER, FTP_PASS)
    ftp.prot_p()  # secure data channel
    return ftp


def _stream_ftp_lines(ftp: FTP_TLS, path: str):
    """Yield decoded text lines from an FTPS file (streaming, not buffered)."""
    sock = ftp.transfercmd(f"RETR {path}")
    fp = sock.makefile("rb")
    try:
        for raw_line in fp:
            yield raw_line.decode("utf-8", errors="replace").rstrip("\r\n")
    finally:
        fp.close()
        sock.close()
        try:
            ftp.voidresp()
        except Exception:
            pass


def _split_lineage_field(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def _species_group_from_lineage(
    taxon_id: str,
    species_name: str,
    lineage_ids_raw: str,
    lineage_names_raw: str,
) -> tuple[str, str, bool]:
    """
    Return the species-level taxon_id and display name for a lineage row,
    and whether that taxon is the species entry of the lineage.

    BV-BRC virus genomes often use strain/subtype taxon IDs in genome_metadata,
    while the genome_lineage file carries the species name and aligned lineage
    ID/name lists. Grouping by the species entry keeps viral collections from
    being split into many strain-level records.
    """
    species_name = species_name.strip()
    lineage_ids = _split_lineage_field(lineage_ids_raw)
    lineage_names = _split_lineage_field(lineage_names_raw)

    if species_name and len(lineage_ids) == len(lineage_names):
        for idx in range(len(lineage_names) - 1, -1, -1):
            if lineage_names[idx] == species_name:
                return lineage_ids[idx], species_name, True

    if species_name:
        return taxon_id, species_name, False

    if lineage_ids and lineage_names and len(lineage_ids) == len(lineage_names):
        return lineage_ids[-1], lineage_names[-1], False

    return taxon_id, f"Organism {taxon_id}", False


def _subtype_taxon_from_lineage(
    lineage_ids_raw: str,
    lineage_names_raw: str,
) -> Optional[tuple[str, str, str]]:
    """
    Return the influenza A subtype a lineage row goes through, with the
    taxon_id and name of NCBI's taxon for it ("H1N1 subtype").
    """
    if SUBTYPE_TAXON_SUFFIX not in lineage_names_raw:
        return None
    lineage_ids = _split_lineage_field(lineage_ids_raw)
    lineage_names = _split_lineage_field(lineage_names_raw)
    if len(lineage_ids) != len(lineage_names):
        return None
    for lineage_id, name in zip(lineage_ids, lineage_names):
        if name.endswith(SUBTYPE_TAXON_SUFFIX):
            subtype = _influenza_subtype(name[: -len(SUBTYPE_TAXON_SUFFIX)])
            if subtype:
                return subtype, lineage_id, name
    return None


def _extract_taxon_groups_ftp() -> tuple[
    dict[str, str],
    dict[str, str],
    dict[str, str],
    set[str],
    dict[str, list[str]],
]:
    """
    Stream genome_lineage files and infer species-level grouping.

    Returns:
        taxon_groups: source taxon_id -> species-level taxon_id for source
            taxon IDs that should be rolled up.
        group_names: species-level taxon_id -> species/display name.
        group_lineages: species-level taxon_id -> the lineage names of its
            first row, as the file gives them.
        species_ids: the species-level taxon_ids that are the species entry
            of a lineage. The others stand in for one: the genus or family
            of a genome without a species, or a genome's own taxon.
        subtype_taxa: influenza A subtype -> [taxon_id, name] of NCBI's
            taxon for it.
    """
    taxon_groups: dict[str, str] = {}
    group_names: dict[str, str] = {}
    group_lineages: dict[str, str] = {}
    species_ids: set[str] = set()
    subtype_taxa: dict[str, list[str]] = {}
    line_count = 0
    group_count = 0
    start_time = time.time()

    for path in GENOME_LINEAGE_PATHS:
        ftp = _connect_ftp()
        file_line_count = 0
        logger.info("Streaming genome_lineage from %s", path)

        try:
            for line in _stream_ftp_lines(ftp, path):
                if file_line_count == 0:
                    file_line_count += 1
                    line_count += 1
                    continue  # skip header

                fields = line.split("\t")
                if len(fields) < LINEAGE_MIN_COLS:
                    file_line_count += 1
                    line_count += 1
                    continue

                taxon_id = fields[LINEAGE_TAXON_ID].strip()
                if not taxon_id:
                    file_line_count += 1
                    line_count += 1
                    continue

                group_id, group_name, is_species = _species_group_from_lineage(
                    taxon_id,
                    fields[LINEAGE_SPECIES],
                    fields[LINEAGE_LINEAGE_IDS],
                    fields[LINEAGE_LINEAGE_NAMES],
                )

                if group_id != taxon_id:
                    taxon_groups.setdefault(taxon_id, group_id)

                if group_name:
                    group_names.setdefault(group_id, group_name)

                if is_species:
                    species_ids.add(group_id)

                group_lineages.setdefault(
                    group_id, fields[LINEAGE_LINEAGE_NAMES],
                )

                subtype_taxon = _subtype_taxon_from_lineage(
                    fields[LINEAGE_LINEAGE_IDS],
                    fields[LINEAGE_LINEAGE_NAMES],
                )
                if subtype_taxon:
                    subtype_taxa.setdefault(
                        subtype_taxon[0], list(subtype_taxon[1:]),
                    )

                group_count += 1
                file_line_count += 1
                line_count += 1
                if line_count % 2_000_000 == 0:
                    elapsed = time.time() - start_time
                    logger.info(
                        "genome_lineage: %dM lines, %d roll-up taxa, "
                        "%d group names (%.0fs)",
                        line_count // 1_000_000,
                        len(taxon_groups),
                        len(group_names),
                        elapsed,
                    )
        finally:
            try:
                ftp.quit()
            except Exception:
                pass

        logger.info(
            "genome_lineage file complete: %s, %d lines",
            path, file_line_count,
        )

    elapsed = time.time() - start_time
    logger.info(
        "genome_lineage complete: %d lines, %d lineage rows, "
        "%d roll-up taxa, %d group names in %.0fs",
        line_count, group_count, len(taxon_groups), len(group_names), elapsed,
    )
    return taxon_groups, group_names, group_lineages, species_ids, subtype_taxa


def _group_taxon_id(taxon_id: str, taxon_groups: dict[str, str]) -> str:
    return taxon_groups.get(taxon_id, taxon_id)


def _aggregate_genome_metadata(
    taxon_groups: dict[str, str],
    influenza_groups: set[str],
) -> tuple[dict[str, dict[str, Any]], dict[str, str]]:
    """
    Stream genome_metadata from FTP and aggregate per species-level taxon_id.

    A genome of a taxon in `influenza_groups` that has a subtype is
    aggregated under "<taxon_id>_<subtype>" instead.

    Returns:
        taxa: dict of taxon_id -> {
            genome_count, countries, hosts, diseases,
            collection_years, earliest_completion
        }
        genome_groups: genome_id -> "<taxon_id>_<subtype>" of the genomes
            aggregated by subtype. genome_summary has no serovar column to
            tell them by.
    """
    taxa: dict[str, dict[str, Any]] = defaultdict(lambda: {
        "genome_count": 0,
        "countries": set(),
        "hosts": set(),
        "diseases": set(),
        "collection_years": set(),
        "earliest_completion": None,
    })
    genome_groups: dict[str, str] = {}

    line_count = 0
    start_time = time.time()

    for path in GENOME_METADATA_PATHS:
        ftp = _connect_ftp()
        file_line_count = 0
        logger.info("Streaming genome_metadata from %s", path)

        try:
            for line in _stream_ftp_lines(ftp, path):
                if file_line_count == 0:
                    file_line_count += 1
                    line_count += 1
                    continue  # skip header

                fields = line.split("\t")
                if len(fields) <= META_DISEASE:
                    file_line_count += 1
                    line_count += 1
                    continue

                source_taxon_id = fields[META_TAXON_ID].strip()
                if not source_taxon_id:
                    file_line_count += 1
                    line_count += 1
                    continue

                taxon_id = _group_taxon_id(source_taxon_id, taxon_groups)
                if taxon_id in influenza_groups:
                    subtype = _influenza_subtype(fields[META_SEROVAR])
                    if subtype:
                        # Interned: a million genomes share these few keys.
                        taxon_id = sys.intern(f"{taxon_id}_{subtype}")
                        genome_groups[fields[META_GENOME_ID].strip()] = taxon_id
                entry = taxa[taxon_id]
                entry["genome_count"] += 1

                country = fields[META_ISOLATION_COUNTRY].strip()
                if country:
                    entry["countries"].add(country)

                host = fields[META_HOST_NAME].strip()
                if host and not _is_placeholder(host):
                    entry["hosts"].add(host)

                disease_raw = fields[META_DISEASE].strip()
                if disease_raw:
                    for d in disease_raw.split(";"):
                        d = d.strip()
                        if d:
                            entry["diseases"].add(d)

                coll_date = fields[META_COLLECTION_DATE].strip()
                if coll_date:
                    try:
                        year = int(coll_date[:4])
                        if 1000 <= year <= 2100:
                            entry["collection_years"].add(year)
                    except (ValueError, IndexError):
                        pass

                comp_date = fields[META_COMPLETION_DATE].strip()
                if comp_date and not comp_date.startswith("1900"):
                    cur = entry["earliest_completion"]
                    if cur is None or comp_date < cur:
                        entry["earliest_completion"] = comp_date

                file_line_count += 1
                line_count += 1
                if line_count % 2_000_000 == 0:
                    elapsed = time.time() - start_time
                    logger.info(
                        "genome_metadata: %dM lines, %d taxa (%.0fs)",
                        line_count // 1_000_000, len(taxa), elapsed,
                    )
        finally:
            try:
                ftp.quit()
            except Exception:
                pass

        logger.info(
            "genome_metadata file complete: %s, %d lines",
            path, file_line_count,
        )

    elapsed = time.time() - start_time
    logger.info(
        "genome_metadata complete: %d lines, %d unique taxa in %.0fs",
        line_count, len(taxa), elapsed,
    )
    return dict(taxa), genome_groups


def _aggregate_genome_summary(
    taxon_groups: dict[str, str],
    genome_groups: dict[str, str],
) -> dict[str, str]:
    """
    Stream genome_summary from FTP and return the latest date_modified
    per species-level taxon_id, or per subtype for the genomes in
    `genome_groups`.
    """
    latest_modified: dict[str, str] = {}

    line_count = 0
    start_time = time.time()

    for path in GENOME_SUMMARY_PATHS:
        ftp = _connect_ftp()
        file_line_count = 0
        logger.info("Streaming genome_summary from %s", path)

        try:
            for line in _stream_ftp_lines(ftp, path):
                if file_line_count == 0:
                    file_line_count += 1
                    line_count += 1
                    continue  # skip header

                fields = line.split("\t")
                if len(fields) <= SUMMARY_DATE_MODIFIED:
                    file_line_count += 1
                    line_count += 1
                    continue

                source_taxon_id = fields[SUMMARY_TAXON_ID].strip()
                taxon_id = genome_groups.get(
                    fields[SUMMARY_GENOME_ID].strip()
                ) or _group_taxon_id(source_taxon_id, taxon_groups)
                date_mod = fields[SUMMARY_DATE_MODIFIED].strip()

                if taxon_id and date_mod:
                    cur = latest_modified.get(taxon_id)
                    if cur is None or date_mod > cur:
                        latest_modified[taxon_id] = date_mod

                file_line_count += 1
                line_count += 1
                if line_count % 2_000_000 == 0:
                    elapsed = time.time() - start_time
                    logger.info(
                        "genome_summary: %dM lines (%.0fs)",
                        line_count // 1_000_000, elapsed,
                    )
        finally:
            try:
                ftp.quit()
            except Exception:
                pass

        logger.info(
            "genome_summary file complete: %s, %d lines",
            path, file_line_count,
        )

    elapsed = time.time() - start_time
    logger.info(
        "genome_summary complete: %d lines, %d taxa with dates in %.0fs",
        line_count, len(latest_modified), elapsed,
    )
    return latest_modified


# ---------------------------------------------------------------------------
# Data API aggregation
# ---------------------------------------------------------------------------


def _fetch_taxon_names(taxon_ids: list[str]) -> dict[str, str]:
    """Return the names BV-BRC's taxonomy has for taxon IDs."""
    taxa = _fetch_json(
        f"{API_BASE}/taxonomy/?in(taxon_id,({','.join(taxon_ids)}))"
        f"&select(taxon_id,taxon_name)&limit({len(taxon_ids)})"
        "&http_accept=application/json"
    )
    return {str(taxon["taxon_id"]): taxon["taxon_name"] for taxon in taxa}


def _aggregate_api_records(
    kind: str,
    taxon_groups: dict[str, str],
    group_names: dict[str, str],
    group_lineages: dict[str, str],
    species_ids: set[str],
) -> dict[str, dict[str, Any]]:
    """
    Count one of the data API's record types per taxon and aggregate it per
    species-level taxon_id, like the genome records.

    One request facets the records by taxon, with the values and date
    ranges of each taxon's records.

    Returns dict of taxon_id -> {
        taxon_name, record_count, countries, hosts, organizations,
        collection_years, earliest_inserted, latest_modified
    }
    """
    collection = COLLECTION_TYPES[kind]
    values = collection.get("values", {})
    facet: dict[str, Any] = {
        "inserted": "min(date_inserted)",
        "modified": "max(date_modified)",
    }
    for key, field in values.items():
        facet[key] = {"type": "terms", "field": field, "limit": -1}
    if "date_field" in collection:
        facet["collected_first"] = f"min({collection['date_field']})"
        facet["collected_last"] = f"max({collection['date_field']})"
    answer = _fetch_json(
        f"{API_BASE}/{collection['data_type']}/",
        form={
            "q": "*:*",
            "rows": "0",
            "json.facet": json.dumps({
                "taxa": {
                    "type": "terms",
                    "field": collection["taxon_field"],
                    "limit": -1,
                    "facet": facet,
                },
            }),
        },
    )
    buckets = answer["facets"]["taxa"]["buckets"]

    own_taxa = collection.get("own_taxa")
    names = group_names
    if own_taxa:
        names = _fetch_taxon_names([str(bucket["val"]) for bucket in buckets])

    taxa: dict[str, dict[str, Any]] = {}
    for bucket in buckets:
        taxon_id = str(bucket["val"])
        if not own_taxa:
            # A record that lists its lineage is already counted under its
            # species. One that names its own taxon is added to the species.
            if collection["taxon_field"] != "taxon_lineage_ids":
                taxon_id = _group_taxon_id(taxon_id, taxon_groups)
            # Only a species makes a group here. A genus or family standing
            # in for one repeats the records of its species where lineages
            # are listed, and its view on bv-brc.org shows them all.
            if taxon_id not in species_ids:
                continue
        if taxon_id not in names:
            continue
        if "within" in collection and collection["within"] not in (
            _split_lineage_field(group_lineages.get(taxon_id, ""))
        ):
            continue
        entry = taxa.setdefault(taxon_id, {
            "taxon_name": names[taxon_id],
            "record_count": 0,
            "countries": set(),
            "hosts": set(),
            "organizations": set(),
            "collection_years": set(),
            "earliest_inserted": None,
            "latest_modified": None,
        })
        entry["record_count"] += bucket["count"]

        for key in values:
            for value in bucket.get(key, {}).get("buckets", []):
                name = str(value["val"]).strip()
                if name and not _is_placeholder(name):
                    entry[key].add(name)

        for key in ("collected_first", "collected_last"):
            try:
                year = int(str(bucket.get(key, ""))[:4])
                if 1000 <= year <= 2100:
                    entry["collection_years"].add(year)
            except ValueError:
                pass

        inserted = str(bucket.get("inserted", ""))[:10]
        if inserted:
            cur = entry["earliest_inserted"]
            if cur is None or inserted < cur:
                entry["earliest_inserted"] = inserted

        modified = str(bucket.get("modified", ""))[:10]
        if modified:
            cur = entry["latest_modified"]
            if cur is None or modified > cur:
                entry["latest_modified"] = modified

    logger.info(
        "%s complete: %d of %d records in %d taxa",
        collection["data_type"],
        sum(entry["record_count"] for entry in taxa.values()),
        answer["response"]["numFound"],
        len(taxa),
    )
    return taxa


# ---------------------------------------------------------------------------
# Record building
# ---------------------------------------------------------------------------


def _build_organism_term(code: str, name: str) -> dict[str, Any]:
    return {
        "@type": "DefinedTerm",
        "name": name,
        "identifier": f"taxonomy:{code}",
        "inDefinedTermSet": "NCBI Taxonomy",
        "url": f"https://www.ncbi.nlm.nih.gov/taxonomy/{code}",
    }


def _build_spatial_coverage(countries: set[str]) -> list[dict[str, str]]:
    result = []
    for country in sorted(countries):
        result.append({
            "@type": "AdministrativeArea",
            "administrativeType": "country",
            "locationType": "collection",
            "name": country,
        })
    return result


def _build_species_list(hosts: set[tuple[str, str]]) -> list[dict[str, str]]:
    result = []
    seen = set()
    for host_name, host_sci in sorted(hosts):
        # BV-BRC's host field often arrives as "Common, Scientific" (e.g.
        # "Human, Homo sapiens"). Prefer the scientific binomial so the
        # standardizer's lookup keys on a known canonical name.
        candidates = []
        if host_sci and host_sci != host_name:
            candidates.append(host_sci)
        if host_name and "," in host_name:
            parts = [p.strip() for p in host_name.split(",") if p.strip()]
            if len(parts) >= 2:
                candidates.append(parts[-1])
        candidates.append(host_name)

        for name in candidates:
            if name and name not in seen:
                result.append({"@type": "DefinedTerm", "name": name})
                seen.add(name)
                break
    return result


def _build_temporal_coverage(
    collection_years: list[int],
) -> Optional[dict[str, Any]]:
    if not collection_years:
        return None
    earliest = min(collection_years)
    latest = max(collection_years)
    return {
        "@type": "TemporalInterval",
        "startDate": str(earliest),
        "endDate": str(latest),
        "temporalType": "collection",
        "name": "Collection Period",
    }


def _build_example_of_work(
    code: str,
    subtype: Optional[str] = None,
) -> dict[str, Any]:
    query = f"eq(taxon_lineage_ids,{code})"
    if subtype:
        query += f"&eq(subtype,{subtype})"
    return {
        "@type": "CreativeWork",
        "about": {
            "@type": "DefinedTerm",
            "displayName": "Genome",
            "name": "Genome",
            "url": "http://purl.obolibrary.org/obo/NCIT_C16629",
            "termCode": "NCIT:C16629",
            "inDefinedTermSet": "NCIT",
        },
        "encodingFormat": copy.deepcopy(ENCODING_FORMAT),
        "schemaVersion": f"{API_BASE}/doc/genome",
        "potentialAction": {
            "@type": "Action",
            "name": "Use API call for an example record",
            "target": (
                f"{API_BASE}/genome/"
                f"?{query}"
                "&select(genome_id,genome_name,taxon_id,taxon_lineage_ids,"
                "isolation_country,"
                "host_common_name,host_name,host_scientific_name,"
                "host_taxon_id)"
                "&sort(+genome_id)&http_accept=application/json&limit(1,0)"
            ),
        },
    }


def _build_api_example_of_work(kind: str, code: str) -> dict[str, Any]:
    collection = COLLECTION_TYPES[kind]
    data_type = collection["data_type"]
    return {
        "@type": "CreativeWork",
        "about": copy.deepcopy(collection["about"]),
        "encodingFormat": copy.deepcopy(ENCODING_FORMAT),
        "schemaVersion": f"{API_BASE}/doc/{data_type}",
        "potentialAction": {
            "@type": "Action",
            "name": "Use API call for an example record",
            "target": (
                f"{API_BASE}/{data_type}/"
                f"?{collection['query'].format(code=code)}"
                "&http_accept=application/json&limit(1,0)"
            ),
        },
    }


def _build_is_based_on(kind: str) -> list[dict[str, Any]]:
    collection = COLLECTION_TYPES[kind]
    if kind == "genome":
        description = (
            "This record aggregated BV-BRC genome data into a single "
            "collection, grouped by species-level NCBI Taxonomy ID, or by "
            "subtype for influenza A. "
            "Collection size, temporal coverage, and dates are derived from "
            "the underlying genome records; descriptive fields such as "
            "measurement technique and conditions of access are manually "
            "curated."
        )
        steps = copy.deepcopy(HOWTO_STEPS)
    else:
        description = (
            f"This record aggregated the BV-BRC {collection['label']} of "
            "one organism into a single collection. "
            "Collection size, temporal coverage, and dates are derived from "
            "the underlying records; descriptive fields such as conditions "
            "of access are manually curated."
        )
        steps = [
            step.format(data_type=collection["data_type"])
            for step in API_HOWTO_STEPS
        ]
    action_obj = {
        "@type": "Action",
        "name": (
            "DataCollection Generation Process in the NIAID Data Ecosystem"
        ),
        "disambiguatingDescription": (
            f"How this BV-BRC {collection['about']['displayName']} "
            "DataCollection Record was "
            "generated for the NIAID Data Ecosystem."
        ),
        "description": description,
        "actionProcess": {
            "@type": "HowTo",
            "step": steps,
        },
    }

    source_obj = {
        "@type": "ResourceCatalog",
        "name": "Bacterial and Viral Bioinformatics Resource Center",
        "url": "https://data.niaid.nih.gov/resources?id=dde_42e839db86d4166d",
    }

    return [action_obj, source_obj]


def _build_description(
    kind: str,
    subject: str,
    url: str,
    version: str,
    countries: set[str],
    hosts: set[tuple[str, str]],
) -> str:
    collection = COLLECTION_TYPES[kind]
    label = collection["label"]
    from_api = "data_type" in collection
    parts = []
    parts.append(
        f"{subject} publicly available from the BV-BRC"
    )
    if version:
        parts[-1] += f" API version {version}"
    parts[-1] += "." if from_api else " and/or FTP."

    # Sequence feature and AMR phenotype records have no place of collection.
    collected = None
    if not from_api or "countries" in collection.get("values", {}):
        collected = f"These {label} were collected from "
        if len(countries) > MAX_NAMES_IN_DESCRIPTION:
            collected += (
                "multiple locations across the world and undisclosed locations"
            )
        elif countries:
            country_list = ", ".join(sorted(countries))
            collected += f"{country_list} and undisclosed locations"
        else:
            collected += "undisclosed locations"

    from_hosts = None
    host_names = sorted(set(h[0] for h in hosts if h[0]))
    if len(host_names) > MAX_NAMES_IN_DESCRIPTION:
        from_hosts = "from multiple host species"
    elif host_names:
        host_list = ", ".join(host_names)
        from_hosts = f"from various host organisms including: {host_list}"

    # One sentence for where the records come from and whom they come from
    if collected and from_hosts:
        parts.append(f"{collected}, {from_hosts}.")
    elif collected:
        parts.append(f"{collected}.")
    elif from_hosts:
        parts.append(f"These {label} are {from_hosts}.")

    parts.append(f"For more details, visit: {url}")
    return " ".join(parts)


def _is_phage(taxon_name: str, lineage_names: list[str]) -> bool:
    return (
        bool(PHAGE_NAME.search(taxon_name))
        or not PHAGE_LINEAGE_NAMES.isdisjoint(lineage_names)
    )


def _build_data_collection(
    code: str,
    taxon_name: str,
    record_count: int,
    group_data: dict[str, Any],
    version: str,
) -> dict[str, Any]:
    kind = group_data["kind"]
    collection = COLLECTION_TYPES[kind]
    subtype = group_data["subtype"]
    url = collection["url"].format(code=code)
    # What the collection holds, for its name and description.
    subject = f"{taxon_name} {collection['label']}"
    if subtype:
        url += f"&filter=eq(subtype,{subtype})"
        subject = f"{taxon_name} {subtype} {collection['label']}"
    elif group_data["unsubtyped"]:
        subject += " of mixed, partial or unknown subtype"

    earliest = group_data["earliest_inserted"]
    latest = group_data["latest_modified"]
    countries = group_data["countries"]
    hosts = group_data["hosts"]
    collection_years = group_data["collection_years"]

    # The host BV-BRC gives for a phage is the bacterium it infects. The hub
    # files bacteria under infectiousAgent, which made that host a second
    # pathogen of the collection.
    if _is_phage(taxon_name, group_data["lineage_names"]):
        hosts = set()

    name = f"BV-BRC {subject}"
    description = _build_description(
        kind, subject, url, version, countries, hosts,
    )

    record: dict[str, Any] = {
        "_id": _make_record_id(code, kind, subtype),
        "@type": "DataCollection",
        "about": copy.deepcopy(collection["about"]),
        "includedInDataCatalog": [
            {
                "@type": "DataCatalog",
                "name": "Bacterial and Viral Bioinformatics Resource Center (BV-BRC)",
                "alternateName": "BV-BRC",
                "url": "https://www.bv-brc.org/",
                "archivedAt": url,
            }
        ],
        "name": name,
        "url": url,
        "description": description,
        "collectionSize": {
            "minValue": record_count,
            "unitText": collection["unit"],
            "@type": "QuantitativeValue",
        },
        "date": _iso_date(latest) or _iso_date(earliest),
        "dateModified": _iso_date(latest),
        "dateCreated": _iso_date(earliest),
        "conditionsOfAccess": "Open",
        "isAccessibleForFree": True,
        "license": (
            "https://www.bv-brc.org/docs/system_documentation/"
            "data_management_sharing.html"
        ),
        "usageInfo": {
            "@type": "CreativeWork",
            "url": (
                "https://www.bv-brc.org/docs/system_documentation/"
                "data_management_sharing.html"
            ),
        },
        "creditText": (
            "see https://www.bv-brc.org/citation for how to cite "
            "this resource"
        ),
    }
    if kind == "genome":
        # These terms were curated for genome records; the other record
        # types have none yet.
        record["measurementTechnique"] = copy.deepcopy(MEASUREMENT_TECHNIQUE)
        record["variableMeasured"] = copy.deepcopy(VARIABLE_MEASURED)
        record["topicCategory"] = copy.deepcopy(TOPIC_CATEGORY)
        record["exampleOfWork"] = _build_example_of_work(code, subtype)
    else:
        record["exampleOfWork"] = _build_api_example_of_work(kind, code)
    record["isBasedOn"] = _build_is_based_on(kind)

    # Infectious agent (the organism itself, or NCBI's taxon of its subtype)
    agent_code, agent_name = group_data["subtype_taxon"] or (code, taxon_name)
    record["infectiousAgent"] = _build_organism_term(agent_code, agent_name)

    # Species (hosts)
    host_list = _build_species_list(hosts)
    if host_list:
        record["species"] = host_list

    # Spatial coverage
    spatial = _build_spatial_coverage(countries)
    if spatial:
        record["spatialCoverage"] = spatial

    # Temporal coverage from collection years
    temporal = _build_temporal_coverage(collection_years)
    if temporal:
        record["temporalCoverage"] = temporal

    # Health conditions (diseases)
    if group_data["diseases"]:
        record["healthCondition"] = [
            {"@type": "DefinedTerm", "name": d}
            for d in sorted(group_data["diseases"])
        ]

    # Funding
    record["funding"] = [
        {
            "@type": "MonetaryGrant",
            "identifier": "U24AI183849",
            "funder": {
                "@type": "Organization",
                "name": (
                    "National Institute of Allergy and Infectious Diseases, "
                    "National Institutes of Health, "
                    "Department of Health and Human Services"
                ),
            },
        }
    ]

    # The program behind the records, which tags their contributing
    # institutions. The institutions themselves are not kept.
    programs = sorted({
        match.group(1)
        for organization in group_data["organizations"]
        if (match := PROGRAM_TAG.search(organization))
    })
    if programs:
        record["sourceOrganization"] = [
            copy.deepcopy(PROGRAMS[program]) for program in programs
        ]

    return record


# ---------------------------------------------------------------------------
# Main class
# ---------------------------------------------------------------------------


class BvBrc(NDEDatabase):
    SQL_DB = "bv_brc_solar.db"
    EXPIRE = dt.timedelta(days=30)

    def __init__(self):
        super().__init__()
        self._version = ""

    def _expire_cache(self):
        """Date the cache as expired, so that the next run downloads everything again."""
        con = sqlite3.connect(os.path.join(self.path, self.SQL_DB))
        try:
            con.execute("UPDATE metadata SET date = '1970-01-01' WHERE name = 'date_created'")
            con.commit()
        except sqlite3.Error as error:
            logger.warning("Could not expire the BV-BRC cache: %s", error)
        finally:
            con.close()

    def upload(self):
        """As NDEDatabase.upload. A download that fails leaves a cache dated today
        with nothing in it, which the next run would parse as a crawl of no records."""
        try:
            return super().upload()
        except Exception:
            self._expire_cache()
            raise

    def load_cache(self):
        """Download BV-BRC genome data via FTP bulk files, count the other record
        types with the data API and yield (_id, json_str) tuples."""
        overall_start = time.time()

        # Fetch the API version
        self._version = _fetch_api_version()
        if self._version:
            logger.info("BV-BRC API version: %s", self._version)

        # Step 1 — Download genome_lineage for species-level grouping
        logger.info(
            "Step 1/4: Downloading genome_lineage from FTP for taxon grouping..."
        )
        (
            taxon_groups, taxon_names, group_lineages, species_ids, subtype_taxa,
        ) = _extract_taxon_groups_ftp()
        influenza_groups = {
            taxon_id for taxon_id, lineage in group_lineages.items()
            if INFLUENZA_A_GENUS in _split_lineage_field(lineage)
        }

        # Step 2 — Download and aggregate genome_metadata from FTP
        logger.info(
            "Step 2/4: Downloading genome_metadata from FTP (%s)...", FTP_HOST
        )
        meta_agg, genome_groups = _aggregate_genome_metadata(
            taxon_groups, influenza_groups,
        )
        if not meta_agg:
            raise RuntimeError("No genome records found in FTP genome_metadata file.")

        # Step 3 — Download and aggregate genome_summary for date_modified
        logger.info("Step 3/4: Downloading genome_summary from FTP...")
        date_mods = _aggregate_genome_summary(taxon_groups, genome_groups)

        # Step 4 — Count the other record types with the data API. Before the
        # first entry is cached: a request that fails must not leave a cache
        # of genome collections only.
        logger.info("Step 4/4: Counting the other record types with the data API...")
        api_aggs = {
            kind: _aggregate_api_records(
                kind, taxon_groups, taxon_names, group_lineages, species_ids,
            )
            for kind, collection in COLLECTION_TYPES.items()
            if "data_type" in collection
        }

        # Build and yield cache entries
        taxon_ids = sorted(meta_agg.keys())
        total_taxa = len(taxon_ids)
        count = 0
        for taxon_id in taxon_ids:
            agg = meta_agg[taxon_id]
            # An influenza A subtype is aggregated under "<taxon_id>_<subtype>".
            code, _, subtype = taxon_id.partition("_")
            taxon_name = taxon_names.get(code, f"Organism {code}")

            earliest = agg["earliest_completion"]
            if earliest:
                parsed = _parse_datetime(earliest)
                earliest = _iso_date(parsed)

            latest = date_mods.get(taxon_id)
            if latest:
                parsed = _parse_datetime(latest)
                latest = _iso_date(parsed)

            cache_entry = {
                "code": code,
                "taxon_name": taxon_name,
                "genome_count": agg["genome_count"],
                "version": self._version,
                "earliest_inserted": earliest,
                "latest_modified": latest,
                "countries": sorted(agg["countries"]),
                "hosts": sorted([[h, h] for h in agg["hosts"]]),
                "collection_years": sorted(agg["collection_years"]),
                "diseases": sorted(agg["diseases"]),
                "record_count": agg["genome_count"],
                "lineage_names": _split_lineage_field(
                    group_lineages.get(code, "")
                ),
            }
            if subtype:
                cache_entry["subtype"] = subtype
                cache_entry["subtype_taxon"] = subtype_taxa.get(subtype)
            elif code in influenza_groups:
                cache_entry["unsubtyped"] = True

            cache_id = _make_record_id(code, subtype=subtype)
            yield (cache_id, json.dumps(cache_entry))
            count += 1

            if count % 5000 == 0:
                logger.info("Built %d / %d cache entries", count, total_taxa)

        for kind, api_agg in api_aggs.items():
            for taxon_id in sorted(api_agg):
                agg = api_agg[taxon_id]
                cache_entry = {
                    "kind": kind,
                    "code": taxon_id,
                    "taxon_name": agg["taxon_name"],
                    "version": self._version,
                    "earliest_inserted": agg["earliest_inserted"],
                    "latest_modified": agg["latest_modified"],
                    "countries": sorted(agg["countries"]),
                    "hosts": sorted([[h, h] for h in agg["hosts"]]),
                    "collection_years": sorted(agg["collection_years"]),
                    "organizations": sorted(agg["organizations"]),
                    "record_count": agg["record_count"],
                    "lineage_names": _split_lineage_field(
                        group_lineages.get(taxon_id, "")
                    ),
                }

                cache_id = _make_record_id(taxon_id, kind)
                yield (cache_id, json.dumps(cache_entry))
                count += 1

        elapsed = time.time() - overall_start
        logger.info(
            "Finished loading cache. Total: %d taxa, Time: %.0f min",
            count, elapsed / 60,
        )

    def parse(self, records):
        """Parse cached records into NDE-schema DataCollection documents."""
        count = 0
        errors = 0
        too_small = 0
        for record in records:
            cache_id = record[0]
            try:
                data = json.loads(record[1])

                if data["record_count"] < MIN_COLLECTION_SIZE:
                    too_small += 1
                    continue

                # Reconstruct the group_data dict from cached JSON
                group_data = {
                    "earliest_inserted": (
                        dt.datetime.fromisoformat(data["earliest_inserted"])
                        if data.get("earliest_inserted") else None
                    ),
                    "latest_modified": (
                        dt.datetime.fromisoformat(data["latest_modified"])
                        if data.get("latest_modified") else None
                    ),
                    "countries": set(data.get("countries", [])),
                    "hosts": set(tuple(h) for h in data.get("hosts", [])),
                    "collection_years": data.get("collection_years", []),
                    "diseases": set(data.get("diseases", [])),
                    "record_count": data.get("record_count", 0),
                    "kind": data.get("kind", "genome"),
                    "subtype": data.get("subtype"),
                    "subtype_taxon": data.get("subtype_taxon"),
                    "unsubtyped": data.get("unsubtyped", False),
                    "lineage_names": data.get("lineage_names", []),
                    "organizations": data.get("organizations", []),
                }

                result = _build_data_collection(
                    data["code"],
                    data["taxon_name"],
                    data["record_count"],
                    group_data,
                    data.get("version", ""),
                )
                if result:
                    yield result
                    count += 1
                    if count % 500 == 0:
                        logger.info("Parsed %s records (errors: %s)", count, errors)
            except Exception as e:
                errors += 1
                logger.error("Error parsing %s: %s", cache_id, e)
                continue

        logger.info("Finished parsing. Total records: %s, Errors: %s", count, errors)
        logger.info(
            "Left out %s collections of fewer than %s records",
            too_small, MIN_COLLECTION_SIZE,
        )
        if not count:
            # Raising discards this crawl's file, and the hub keeps the last one.
            self._expire_cache()
            raise RuntimeError("No BV-BRC record was parsed")
