import copy
import re
from collections import defaultdict

import biothings.hub.databuild.builder as builder
import biothings.utils.mongo as mongo
from biothings.utils.dataload import merge_struct
from pymongo import UpdateOne

# An NIH project number, with or without its application type and support year
# ("1U01HL150852-01" and "U01HL150852" are one grant).
NIH_PROJECT_NUMBER = re.compile(r"[1-9]?([A-Z][0-9A-Z]{2}[A-Z]{2}\d{6})(?:-\d{2}[0-9A-Z]*)?")
DEGREES = re.compile(r",\s*(?:ph\.?\s?d|m\.?d|m\.?p\.?h|m\.?sc?|dr\.?\s?p\.?h|sc\.?d|r\.?n|dvm|pharm\.?d)\b.*$", re.I)
# An INSDC study accession (ENA ERP, SRA SRP, DDBJ DRP): the SRA crawler's records are ncbi_sra_<accession>.
SRA_STUDY = re.compile(r"[EDS]RP\d+")
BIOPROJECT_CATALOG = "NCBI BioProject"
ACD_CATALOG = "accessclinicaldata@NIAID (ACD@NIAID)"


def _as_list(value):
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def _name_key(name):
    """A person or organization name without degrees, case or punctuation."""
    name = DEGREES.sub("", str(name or "")).replace("&", "and")
    return re.sub(r"[^a-z0-9]+", " ", name.casefold()).strip()


def _author_key(author):
    if not isinstance(author, dict):
        return ("value", str(author))
    name = author.get("name") or " ".join(str(author.get(part) or "") for part in ("givenName", "familyName"))
    if key := _name_key(name):
        return ("name", key)
    return ("identifier", str(author.get("identifier") or ""))


def _funding_key(grant):
    if not isinstance(grant, dict):
        return ("value", str(grant))
    if identifier := re.sub(r"\s", "", str(grant.get("identifier") or "")).upper():
        match = NIH_PROJECT_NUMBER.fullmatch(identifier)
        return ("grant", match.group(1) if match else identifier)
    funders = _as_list(grant.get("funder"))
    return ("funder", tuple(sorted(_name_key(f.get("name")) for f in funders if isinstance(f, dict))))


# The fields identifier_deduplication can combine instead of letting one record win.
COMBINE_KEYS = {"author": _author_key, "funding": _funding_key}


def combine_entries(first, second, key):
    """The entries of two records' field, one per key, keeping the fuller of two that match."""
    kept = {}
    for entry in _as_list(first) + _as_list(second):
        entry_key = key(entry)
        if entry_key not in kept or (isinstance(entry, dict) and len(entry) > len(kept[entry_key])):
            kept[entry_key] = entry
    return list(kept.values())


def merge_matched_docs(base_doc, provenance_doc, combine_fields=()):
    """Merge two records of one dataset: catalogs are combined, a field only one record has is kept,
    the base record wins the other fields, except `combine_fields`, whose entries are combined."""
    before_merge = {field: copy.deepcopy(base_doc.get(field)) for field in combine_fields}
    merged_doc = merge_struct(
        base_doc,
        provenance_doc,
        aslistofdict="includedInDataCatalog",
        include=["includedInDataCatalog"],
    )
    for field in combine_fields:
        if combined := combine_entries(before_merge[field], provenance_doc.get(field), COMBINE_KEYS[field]):
            merged_doc[field] = combined
    return merged_doc


class NDEDataBuilder(builder.DataBuilder):
    """Merge order for NDE data sources. Highest priority is merged last"""

    def merge_order(self, other_sources):
        self.logger.info("Other sources: %s", other_sources)
        # Priority list of sources to merge from highest to lowest
        priority = [
            "massive",
            "gse_ncbi_geo",
            "lincs",
            "empiar",
            # ProteomeXchange's own record (repository url, files, publisher) wins over OmicsDI's copy.
            "proteomexchange",
            "omicsdi",
            "immport",
            "immunespace",
            "veupathdb",
            "veupath_collections",
            "covid_radx",
            "dbgap",
        ]
        # Reverse list b/c sources are upserted so highest priority needs to be merged last
        for source in reversed(priority):
            if source in other_sources:
                other_sources.append(other_sources.pop(other_sources.index(source)))
        self.logger.info("This is the merge order: %s", other_sources)
        return other_sources

    def deduplication(self, sources, duplicate):
        db = mongo.get_target_db()
        collection_name = self.target_backend.target_name
        collection = db[collection_name]

        projection = {"_id": 1, "doi": 1, "includedInDataCatalog": 1}
        doi_filter = {"doi": {"$exists": True, "$nin": [None, ""]}}

        def prefix_query(source):
            return {**doi_filter, "_id": {"$regex": f"^{re.escape(source)}"}}

        def doi_key(doc):
            doi = doc.get("doi")
            if not doi:
                return None
            if isinstance(doi, list):
                doi = tuple(value for value in doi if value not in (None, ""))
            return doi or None

        def track_doc(docs_by_doi, counts_by_doi, key, doc):
            counts_by_doi[key] += 1
            if len(docs_by_doi[key]) < 2:
                docs_by_doi[key].append(doc)

        def scan_by_prefix(source):
            cursor = collection.find(prefix_query(source), projection, no_cursor_timeout=True).batch_size(1000)
            try:
                yield from cursor
            finally:
                cursor.close()

        self.logger.info(f"Scanning documents with duplicate {duplicate} and sources {sources} in {collection_name}")

        source_docs_by_doi = defaultdict(list)
        source_counts_by_doi = defaultdict(int)
        source_doc_count = 0
        for source in sources:
            for doc in scan_by_prefix(source):
                key = doi_key(doc)
                if key is not None:
                    track_doc(source_docs_by_doi, source_counts_by_doi, key, doc)
                    source_doc_count += 1

        self.logger.info(f"Found {len(source_docs_by_doi)} DOI groups from {source_doc_count} source records")

        duplicate_docs_by_doi = defaultdict(list)
        duplicate_counts_by_doi = defaultdict(int)
        duplicate_doc_count = 0
        for doc in scan_by_prefix(duplicate):
            key = doi_key(doc)
            if key in source_docs_by_doi:
                track_doc(duplicate_docs_by_doi, duplicate_counts_by_doi, key, doc)
                duplicate_doc_count += 1

        self.logger.info(
            f"Found {len(duplicate_docs_by_doi)} matching DOI groups from {duplicate_doc_count} duplicate records"
        )

        # records to be deleted
        records_to_delete = []
        # bulk operations
        bulk_operations = []
        count = 0

        def flush_writes():
            nonlocal count
            if not bulk_operations:
                return
            collection.bulk_write(bulk_operations)
            count += len(bulk_operations)
            self.logger.info(f"{count} records updated")
            bulk_operations.clear()
            delete_result = collection.delete_many({"_id": {"$in": records_to_delete}})
            self.logger.info(f"Deleted {delete_result.deleted_count} duplicate records in batch")
            records_to_delete.clear()

        group = 0
        skipped_count = 0
        for group, (doi, dupe_docs) in enumerate(duplicate_docs_by_doi.items(), start=1):
            # A single DOI can be shared by the duplicate source (e.g. zenodo), the
            # authoritative source (e.g. dryad/tycho), and occasionally an unrelated
            # source (e.g. figshare re-publishing the dataset under the same DOI).
            # Select exactly one duplicate doc and one source doc to merge, ignoring
            # any other sources, rather than crashing the whole post-merge job.
            source_docs = source_docs_by_doi[doi]
            dupe_count = duplicate_counts_by_doi[doi]
            source_count = source_counts_by_doi[doi]

            if dupe_count != 1 or source_count != 1:
                skipped_count += 1
                sample_ids = [doc["_id"] for doc in [*dupe_docs, *source_docs]]
                self.logger.warning(
                    f"Skipping deduplication group {group}: expected one '{duplicate}' document and one "
                    f"source document, but got {dupe_count} duplicate documents and {source_count} "
                    f"source documents. Sample IDs: {sample_ids}"
                )
                continue

            _id = source_docs[0]["_id"]
            source_includedInDataCatalog = source_docs[0].get("includedInDataCatalog")
            dupe_includedInDataCatalog = dupe_docs[0].get("includedInDataCatalog")

            # merge the includedInDataCatalog field
            if not isinstance(source_includedInDataCatalog, list):
                source_includedInDataCatalog = [source_includedInDataCatalog]
            if not isinstance(dupe_includedInDataCatalog, list):
                dupe_includedInDataCatalog = [dupe_includedInDataCatalog]

            update_op = UpdateOne(
                {"_id": _id},
                {"$set": {"includedInDataCatalog": source_includedInDataCatalog + dupe_includedInDataCatalog}},
            )
            bulk_operations.append(update_op)
            records_to_delete.extend(doc["_id"] for doc in dupe_docs)

            if len(bulk_operations) == 1000:
                flush_writes()

        flush_writes()

        self.logger.info(
            f"Merging complete. {group} groups found. Updated {count} records. Skipped {skipped_count} groups"
        )

    def identifier_deduplication(
        self,
        identifier_source_catalog,
        source_catalogs,
        prefer_matching_catalog_doc=False,
        keep_identifier_source_id=False,
        combine_fields=(),
    ):
        """Given a source catalog (e.g., Data Discovery Engine (DDE)) and a list of primary source catalogs
        (e.g., NCBI Gene Expression Omnibus (NCBI GEO)), find and match the identifers from the source catalog
        to the _id fields of documents from the source catalogs. Merge the resulting documents.

        Args:
            identifier_source_catalog (str): The name of the source identifier catalog to search
                (e.g., "Data Discovery Engine (DDE)")
            source_catalogs (list): A list of source catalogs to match against
                (e.g., ["NCBI Gene Expression Omnibus (NCBI GEO)", "accessclinicaldata@NIAID (ACD@NIAID)"])
            prefer_matching_catalog_doc (bool): When True, keep matching source catalog fields authoritative and
                merge identifier-source catalog provenance into that record.
            keep_identifier_source_id (bool): When True, the merged record keeps the identifier-source catalog _id
                and the matching records are deleted. Otherwise it keeps the matching source catalog _id and the
                identifier-source record is deleted.
            combine_fields (tuple): Fields (keys of COMBINE_KEYS: "author", "funding") whose entries from both
                records are combined and deduplicated instead of one record's winning.

        Flag combinations (I = identifier-source record, M = matching source catalog record):

        prefer_matching_catalog_doc | keep_identifier_source_id | _id kept | fields that win | deleted | used by
        ----------------------------+---------------------------+----------+-----------------+---------+----------------
        False                       | False                     | M        | I               | I       | DDE, Qiita
        True                        | False                     | M        | M               | I       | ProteomeXchange
        False                       | True                      | I        | I               | M       | Vivli
        True                        | True                      | I        | M               | M       |

        In every case includedInDataCatalog entries are combined, fields present on only one record are kept, and
        "fields that win" settles fields both records have. When one I matches several M, each M record that keeps
        its _id is merged with its own copy of I; under False/True the record keeping I's _id gathers every M's
        catalog and fields, while True/True keeps only the last M catalog.

        """
        db = mongo.get_target_db()
        collection_name = self.target_backend.target_name
        collection = db[collection_name]

        self.logger.info(
            f"Aggregating documents with duplicate {identifier_source_catalog} and sources {source_catalogs} in {collection_name}"
        )

        matching_doc_catalog_names = {
            "$cond": {
                "if": {"$isArray": "$$doc.includedInDataCatalog.name"},
                "then": "$$doc.includedInDataCatalog.name",
                "else": ["$$doc.includedInDataCatalog.name"],
            }
        }

        # Aggregation pipeline to match identifier-source documents with source-catalog documents
        pipeline = [
            # Stage 1: Match unmerged documents from the identifier source catalog
            {
                "$match": {
                    "$and": [
                        {"includedInDataCatalog.name": identifier_source_catalog},
                        {"includedInDataCatalog.name": {"$nin": source_catalogs}},
                    ]
                }
            },
            # Stage 2: keep original doc and ensure identifier is an array
            {
                "$addFields": {
                    "original_doc": "$$ROOT",
                    "identifier_array": {
                        "$cond": {
                            "if": {"$isArray": "$identifier"},
                            "then": "$identifier",
                            "else": ["$identifier"],
                        }
                    },
                }
            },
            # Stage 3: Lowercase identifiers for join
            {
                "$addFields": {
                    "identifier_normalized": {
                        "$map": {
                            "input": "$identifier_array",
                            "as": "id",
                            "in": {"$toLower": {"$toString": "$$id"}},
                        }
                    }
                }
            },
            # Stage 4: Fast lookup by foreignField "_id" (uses the _id index)
            {
                "$lookup": {
                    "from": collection_name,
                    "localField": "identifier_normalized",
                    "foreignField": "_id",
                    "as": "matching_docs",
                }
            },
            # Stage 5: Keep only matches from the requested source catalogs
            {
                "$addFields": {
                    "matching_catalog_docs": {
                        "$filter": {
                            "input": "$matching_docs",
                            "as": "doc",
                            "cond": {
                                "$and": [
                                    {"$ne": ["$$doc._id", "$_id"]},
                                    {
                                        "$gt": [
                                            {
                                                "$size": {
                                                    "$setIntersection": [matching_doc_catalog_names, source_catalogs]
                                                }
                                            },
                                            0,
                                        ]
                                    },
                                ]
                            },
                        }
                    }
                }
            },
            {"$match": {"matching_catalog_docs": {"$ne": []}}},
            # Stage 6: Project useful fields for review
            {
                "$project": {
                    "_id": 1,
                    "original_doc": 1,
                    "matching_count": {"$size": "$matching_catalog_docs"},
                    "matching_ids": "$matching_catalog_docs._id",
                    "matching_catalogs": "$matching_catalog_docs",
                }
            },
        ]

        results = collection.aggregate(pipeline)
        self.logger.info("Aggregation complete. Merging and deleting duplicate records")

        # logger.info(f"Found {len(results)} DDE documents with matches in {source_catalogs}")

        # for doc in results[:2]:
        #     logger.info(f"DDE doc {doc['_id']} matches: {doc['matching_ids']}")
        #     # logger.info(f"original doc: {doc['original_doc']}")
        #     logger.info(f"matching docs: {doc['matching_catalogs']}")

        # records to be deleted
        records_to_delete = []
        # bulk operations
        bulk_operations = []
        count = 0

        for result in results:
            if not keep_identifier_source_id:
                records_to_delete.append(result.get("_id"))

            identifier_doc = result["original_doc"]
            for matching_doc in result["matching_catalogs"]:
                if keep_identifier_source_id:
                    records_to_delete.append(matching_doc["_id"])
                    merged_id = result["_id"]
                else:
                    merged_id = matching_doc["_id"]
                    # merge_struct changes its first record, so each M gets its own copy of I.
                    identifier_doc = copy.deepcopy(result["original_doc"])

                if prefer_matching_catalog_doc:
                    base_doc = matching_doc
                    provenance_doc = identifier_doc
                else:
                    base_doc = identifier_doc
                    provenance_doc = matching_doc
                merged_doc = merge_matched_docs(base_doc, provenance_doc, combine_fields)
                merged_doc["_id"] = merged_id
                bulk_operations.append(
                    UpdateOne(
                        {"_id": merged_doc["_id"]},
                        {"$set": merged_doc},
                        upsert=True,
                    )
                )
                count += 1

                if len(bulk_operations) == 1000:
                    collection.bulk_write(bulk_operations)
                    bulk_operations = []
                    count += 1000
                    self.logger.info(f"{count} records updated")

        if bulk_operations:
            collection.bulk_write(bulk_operations)
            self.logger.info(f"Final batch: {len(bulk_operations)} records updated")

        if records_to_delete:
            delete_result = collection.delete_many({"_id": {"$in": records_to_delete}})
            self.logger.info(f"Deleted {delete_result.deleted_count} duplicate records")

    def add_sra_bioprojects(self, catalog):
        """Add the BioProject accessions of the SRA studies a catalog's records name in identifier.

        The SRA record of a study (ncbi_sra_<accession>) names the study's BioProject in isBasedOn, so
        identifier_deduplication can then match the catalog's records to the BioProject records.
        """
        db = mongo.get_target_db()
        collection = db[self.target_backend.target_name]

        identifiers = {}
        for doc in collection.find({"includedInDataCatalog.name": catalog}, {"identifier": 1}):
            if any(SRA_STUDY.fullmatch(str(value)) for value in _as_list(doc.get("identifier"))):
                identifiers[doc["_id"]] = _as_list(doc.get("identifier"))
        sra_ids = {
            f"ncbi_sra_{str(value).lower()}"
            for values in identifiers.values()
            for value in values
            if SRA_STUDY.fullmatch(str(value))
        }
        bioprojects = defaultdict(list)
        for sra_doc in collection.find({"_id": {"$in": sorted(sra_ids)}}, {"isBasedOn": 1}):
            for based_on in _as_list(sra_doc.get("isBasedOn")):
                if not isinstance(based_on, dict) or not based_on.get("identifier"):
                    continue
                catalogs = _as_list(based_on.get("includedInDataCatalog"))
                if any(isinstance(c, dict) and c.get("name") == BIOPROJECT_CATALOG for c in catalogs):
                    bioprojects[sra_doc["_id"]].append(based_on["identifier"])

        operations = []
        for _id, values in identifiers.items():
            found = [
                bioproject
                for value in values
                if SRA_STUDY.fullmatch(str(value))
                for bioproject in bioprojects.get(f"ncbi_sra_{str(value).lower()}", [])
            ]
            if new := [bioproject for bioproject in dict.fromkeys(found) if bioproject not in values]:
                operations.append(UpdateOne({"_id": _id}, {"$set": {"identifier": values + new}}))
        if operations:
            collection.bulk_write(operations)
        self.logger.info("Added BioProject accessions to %d %s records", len(operations), catalog)

    def delete_unmerged_empiar_records(self):
        """Remove direct EMPIAR records that did not merge with OMICS-DI."""
        db = mongo.get_target_db()
        collection_name = self.target_backend.target_name
        collection = db[collection_name]

        delete_result = collection.delete_many(
            {
                "includedInDataCatalog.name": "Electron Microscopy Public Image Archive (EMPIAR)",
                "$nor": [{"includedInDataCatalog.name": "Omics Discovery Index (OmicsDI)"}],
            }
        )
        self.logger.info(
            "Deleted %d direct-only EMPIAR records that did not merge with OMICS-DI",
            delete_result.deleted_count,
        )

    def nctid_deduplication(self, catalog, winning_catalog):
        """Merge each record only `catalog` holds into the `winning_catalog` record with its nctid. The
        `winning_catalog` record keeps its _id and wins the fields both have; the other record is deleted."""
        collection = mongo.get_target_db()[self.target_backend.target_name]
        query = {"includedInDataCatalog.name": catalog, "includedInDataCatalog.1": {"$exists": False}}
        docs_by_nctid = {}
        for doc in collection.find({**query, "nctid": {"$exists": True}}):
            for nctid in _as_list(doc["nctid"]):
                docs_by_nctid.setdefault(nctid, doc)
        updates, merged_ids = [], set()
        query = {"includedInDataCatalog.name": winning_catalog, "nctid": {"$in": list(docs_by_nctid)}}
        for winning_doc in collection.find(query):
            for nctid in _as_list(winning_doc["nctid"]):
                if (doc := docs_by_nctid.get(nctid)) is not None and doc["_id"] not in merged_ids:
                    winning_doc = merge_matched_docs(winning_doc, doc)
                    merged_ids.add(doc["_id"])
            updates.append(UpdateOne({"_id": winning_doc["_id"]}, {"$set": winning_doc}))
        if updates:
            collection.bulk_write(updates)
        if merged_ids:
            collection.delete_many({"_id": {"$in": list(merged_ids)}})
        self.logger.info(f"Merged {len(merged_ids)} {catalog} records into {winning_catalog} records by nctid")

    def post_merge(self, source_names, batch_size, job_manager):
        duplicate = "zenodo"
        sources = ["dryad", "tycho"]
        self.deduplication(sources, duplicate)

        # A Qiita study submitted to EBI is also a BioProject record. Qiita, the originating source, wins
        # the fields both have. The BioProject record keeps its _id, so the SRA record's isBasedOn link to it
        # still holds and DDE's curation below still merges into it.
        self.add_sra_bioprojects("Qiita")
        self.identifier_deduplication("Qiita", [BIOPROJECT_CATALOG])

        identifier_source_catalog = "Data Discovery Engine (DDE)"
        source_catalogs = [
            "NCBI Gene Expression Omnibus (NCBI GEO)",
            "Mass Spectrometry Interactive Virtual Environment (MassIVE)",
            "NCBI BioProject",
            "Protein Data Bank (PDB)",
        ]
        self.identifier_deduplication(identifier_source_catalog, source_catalogs)

        self.identifier_deduplication(
            "ProteomeXchange",
            ["Mass Spectrometry Interactive Virtual Environment (MassIVE)"],
            prefer_matching_catalog_doc=True,
        )

        # Vivli's record wins, but RADx's grants and investigators are kept beside Vivli's
        # sponsor and organization author rather than dropped.
        self.identifier_deduplication(
            "Vivli",
            ["COVID Rapid Acceleration of Diagnostics (RADx) Data Hub"],
            keep_identifier_source_id=True,
            combine_fields=("author", "funding"),
        )

        # ACD@NIAID's copy of a study that ImmPort or Vivli also holds is merged into their record, which wins.
        self.identifier_deduplication(
            ACD_CATALOG, ["Immunology Database and Analysis Portal (ImmPort)"], prefer_matching_catalog_doc=True
        )
        self.nctid_deduplication(ACD_CATALOG, "Vivli")

        if "empiar" in source_names:
            self.delete_unmerged_empiar_records()
