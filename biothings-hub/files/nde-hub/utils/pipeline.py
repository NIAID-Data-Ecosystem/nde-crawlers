"""The single upload pipeline that every NDE source runs through.

`nde_upload_wrapper` decorates an uploader's `load_data` and runs the records
through every applicable stage. A stage is applicable when

  * the records in front of it carry the field it works on (`funding`,
    `species`, `pmids`, ...), and
  * for the stages driven by a curated file (`measurementTechnique`,
    `topicCategory`, ...), that file exists for this source (files curated
    in Google Sheets are refreshed from them first, `utils/drive_lookups.py`),
    and for the stages driven by a lookup source (`mdc`), its collection
    holds data.

An inapplicable stage does not open its lookup tables, a database connection
or the network. Whole-pipeline statistics count every defined tracked field,
including fields whose utility is explicitly skipped or has no lookup file.

Records are processed in batches of 10,000 by default.

At the end of an upload, each active stage logs repository-wide counts for the
fields it manages (`Pipeline util stats`). The same counts are then logged for
the pipeline as a whole, counting each record once however many stages touched
it (`Pipeline augmentation summary`). For each field:

    records, values       populated records and values, before -> after
    changed               records whose field changed at all, split into
                          added (was empty), modified and removed (now empty)
    augmented             records whose field gained values
    rewritten             records whose existing values were replaced, e.g. a
                          term by its standardized form or a DOI stub by the
                          full citation
    values_added          values that are new
    values_rewritten      values that replaced an existing one
    values_removed        values dropped with no replacement

A stage's own line adds up its fields and names the ones it augmented and
rewrote; each summary field line names the stages that did.

Usage in an uploader::

    class MySourceUploader(NDESourceUploader):
        name = "my_source"

The base class already decorates `load_data`. Override it (keeping
`@nde_upload_wrapper`) when the records need custom parsing. Two optional
settings on the uploader change the pipeline:

    post_process(self, doc)      applied after the augmenting stages, before
                                 the first active of `mdc`, `lineage` and
                                 `corrections` (last when none is active);
                                 return the document or None to drop it
    skip_stages = ("...",)       stage names this source should not run
"""

import functools
import hashlib
import importlib
import os
import time
from collections import Counter
from itertools import batched

import bson
import orjson
from config import logger

from .common import as_list, dict_entries, supports_description_enrichment, supports_term_standardization
from .validate import (
    TERM_FIELDS,
    add_date,
    add_metadata_score,
    check_schema,
    clean_description,
    drop_placeholder_terms,
)

DEFAULT_BATCH_SIZE = 10_000
MONGO_DOC_SIZE_LIMIT = 16 * 1024 * 1024
# Records without an _id each get a warning up to this many; the total is logged at the end.
_MAX_LOGGED_WITHOUT_ID = 10


# ---------------------------------------------------------------------------
# Stage definition
# ---------------------------------------------------------------------------
class Stage:
    """One pipeline stage, implemented by the module `utils/<name>.py`.

    entry            the module's function: takes (batch, source), returns or yields the records
    needs            record predicate: the stage runs on a batch when a record satisfies it.
                     Without one it runs on every batch
    eligible_only    the function gets only the records that satisfy `needs`, and changes them in place
    tracked_fields   the fields the stage changes, for the statistics

    The module may also define:

    lookup_file(source)   the curated file driving the stage; the stage is skipped when the file is missing
    COLLECTION            the lookup collection driving the stage; the stage is skipped while it is empty
    reset_caches()        called at the start of each upload

    The module is imported at the start of the first upload that doesn't skip the
    stage, so importing this file loads none of text2term, rdflib or Bio.
    """

    def __init__(self, name, entry, needs=None, eligible_only=False, tracked_fields=()):
        self.name = name
        self.tracked_fields = tuple(tracked_fields)
        self._entry = entry
        self._needs = needs
        self._eligible_only = eligible_only

    def _module(self):
        return importlib.import_module(f"{__package__}.{self.name}")

    def applies(self, batch):
        return self._needs is None or any(self._needs(doc) for doc in batch)

    def run(self, batch, source):
        # post_process is a function of the uploader, not of a module.
        entry = self._entry if callable(self._entry) else getattr(self._module(), self._entry)
        if not self._eligible_only:
            return entry(batch, source)
        list(entry([doc for doc in batch if self._needs(doc)], source))
        return batch

    def reset(self):
        """Drop any lookup data cached by a previous upload in this process."""
        if reset_caches := getattr(self._module(), "reset_caches", None):
            reset_caches()

    def available(self, source):
        """False when the lookup collection or lookup file driving this stage is missing.

        A lookup file curated in a Google Sheet is first brought up to date with it.
        """
        module = self._module()
        if collection := getattr(module, "COLLECTION", None):
            from .lookups import ready

            if ready(collection):
                return True
            logger.debug("Pipeline: lookup collection %s is empty or missing, skipping stage %s", collection, self.name)
            return False
        if not hasattr(module, "lookup_file"):
            return True
        from .drive_lookups import refresh

        path = module.lookup_file(source)
        refresh(self.name, path)
        if os.path.exists(path):
            return True
        logger.debug("Pipeline: no %s lookup file for %s (%s), skipping stage", self.name, source, path)
        return False


# ---------------------------------------------------------------------------
# Per-stage statistics
# ---------------------------------------------------------------------------
_RECORD_COUNTS = (
    "records_seen",
    "records_processed",
    "records_output",
    "records_changed",
    "records_added",
    "records_dropped",
    "records_augmented",
    "records_rewritten",
)
_VALUE_CHANGES = ("values_added", "values_rewritten", "values_removed")
_FIELD_COUNTS = (
    "records_before",
    "records_after",
    "values_before",
    "values_after",
    "changed",
    "added",
    "modified",
    "removed",
    "augmented",
    "rewritten",
) + _VALUE_CHANGES

# Values are compared by their JSON form, so key order never counts as a change.
_VALUE_KEY_OPTIONS = orjson.OPT_SORT_KEYS | orjson.OPT_NON_STR_KEYS


def _new_stats(fields):
    return {
        **dict.fromkeys(_RECORD_COUNTS, 0),
        "fields": {field: dict.fromkeys(_FIELD_COUNTS, 0) for field in fields},
    }


def _record_key(doc, occurrences):
    identifier = doc.get("_id") if isinstance(doc, dict) else None
    try:
        hash(identifier)
    except TypeError:
        identifier = repr(identifier)
    base = ("_id", identifier) if identifier is not None else ("object", id(doc))
    occurrence = occurrences.get(base, 0)
    occurrences[base] = occurrence + 1
    return base, occurrence


def _field_values(doc, field):
    """The values of `field` in `doc`: a list's items, or the value itself."""
    value = doc
    for part in field.split("."):
        if not isinstance(value, dict) or part not in value:
            return ()
        value = value[part]
    if not value:
        return ()
    return value if isinstance(value, (list, tuple, set)) else (value,)


def _value_key(value):
    """A 16-byte digest of `value`'s JSON form: equal values get equal keys.

    Not the JSON itself: orjson's result keeps its whole output buffer (4 KB or
    more with orjson 3.13, whatever the length), and a batch holds a key for
    every tracked value twice (ncbi_sra: about 500,000, 2 GB per snapshot).
    """
    try:
        text = orjson.dumps(value, option=_VALUE_KEY_OPTIONS, default=repr)
    except TypeError:  # orjson.JSONEncodeError, e.g. an integer beyond 64 bits
        return hashlib.blake2b(repr(value).encode(), digest_size=16, person=b"repr").digest()
    return hashlib.blake2b(text, digest_size=16).digest()


def _snapshot_docs(docs, fields, *, keyed):
    """Each document's values for `fields`, by record.

    A keyed snapshot holds a digest of every value's JSON form instead of the value: it
    survives a stage editing the documents in place, and the values can be
    diffed. Unkeyed snapshots are only for batches no stage will touch.
    """
    occurrences = {}
    snapshot = {}
    for doc in docs:
        values = {field: _field_values(doc, field) for field in fields}
        if keyed:
            values = {field: tuple(map(_value_key, field_values)) for field, field_values in values.items()}
        snapshot[_record_key(doc, occurrences)] = values
    return snapshot


def _value_diff(before_keys, after_keys):
    """Split one record's field change into (appended, rewritten, dropped) values.

    The values are compared as multisets of their keys. When a stage both
    removed and added values, each added value is paired with a removed one as
    a rewrite; the rest were appended or dropped outright.
    """
    if not before_keys:
        return len(after_keys), 0, 0
    if not after_keys:
        return 0, 0, len(before_keys)
    before_counts = Counter(before_keys)
    after_counts = Counter(after_keys)
    new = (after_counts - before_counts).total()
    gone = (before_counts - after_counts).total()
    rewritten = min(new, gone)
    return new - rewritten, rewritten, gone - rewritten


def _update_stage_stats(stats, before, after, *, applied):
    stats["records_seen"] += len(before)
    if applied:
        stats["records_processed"] += len(before)
        stats["records_output"] += len(after)

    before_keys = set(before)
    after_keys = set(after)
    stats["records_added"] += len(after_keys - before_keys)
    stats["records_dropped"] += len(before_keys - after_keys)

    changed_records = before_keys ^ after_keys
    augmented_records = set()
    rewritten_records = set()
    for field, field_stats in stats["fields"].items():
        for key in before_keys | after_keys:
            before_values = before.get(key, {}).get(field, ())
            after_values = after.get(key, {}).get(field, ())

            field_stats["records_before"] += bool(before_values)
            field_stats["records_after"] += bool(after_values)
            field_stats["values_before"] += len(before_values)
            field_stats["values_after"] += len(after_values)

            if before_values == after_values:
                continue
            changed_records.add(key)
            field_stats["changed"] += 1
            if not before_values and after_values:
                field_stats["added"] += 1
            elif before_values and not after_values:
                field_stats["removed"] += 1
            else:
                field_stats["modified"] += 1

            appended, rewritten, dropped = _value_diff(before_values, after_values)
            field_stats["values_added"] += appended
            field_stats["values_rewritten"] += rewritten
            field_stats["values_removed"] += dropped
            if appended:
                field_stats["augmented"] += 1
                augmented_records.add(key)
            if rewritten:
                field_stats["rewritten"] += 1
                rewritten_records.add(key)

    stats["records_changed"] += len(changed_records)
    stats["records_augmented"] += len(augmented_records)
    stats["records_rewritten"] += len(rewritten_records)


def _names(names):
    return ",".join(names) or "none"


def _stats_line(stats):
    """Record counts, value totals and the fields augmented / rewritten."""
    fields = stats["fields"]
    counts = [f"{key}={stats[key]}" for key in _RECORD_COUNTS]
    counts += [f"{key}={sum(field_stats[key] for field_stats in fields.values())}" for key in _VALUE_CHANGES]
    counts.append("fields_augmented=" + _names(field for field, s in fields.items() if s["augmented"]))
    counts.append("fields_rewritten=" + _names(field for field, s in fields.items() if s["rewritten"]))
    return " ".join(counts)


def _field_line(field_stats):
    return (
        "records={records_before}->{records_after} values={values_before}->{values_after} "
        "changed={changed} added={added} modified={modified} removed={removed} "
        "augmented={augmented} rewritten={rewritten} "
        "values_added={values_added} values_rewritten={values_rewritten} values_removed={values_removed}"
    ).format(**field_stats)


def _log_stats(source, stages, stage_stats, summary):
    repository = source or "unknown"
    for stage in stages:
        stats = stage_stats[stage.name]
        logger.info("Pipeline util stats: repository=%s util=%s %s", repository, stage.name, _stats_line(stats))
        for field, field_stats in stats["fields"].items():
            logger.info(
                "Pipeline util stats: repository=%s util=%s field=%s %s",
                repository,
                stage.name,
                field,
                _field_line(field_stats),
            )

    logger.info("Pipeline augmentation summary: repository=%s %s", repository, _stats_line(summary))
    for field, field_stats in summary["fields"].items():
        by_stage = [(stage.name, stage_stats[stage.name]["fields"].get(field)) for stage in stages]
        logger.info(
            "Pipeline augmentation summary: repository=%s field=%s %s augmented_by=%s rewritten_by=%s",
            repository,
            field,
            _field_line(field_stats),
            _names(name for name, s in by_stage if s and s["augmented"]),
            _names(name for name, s in by_stage if s and s["rewritten"]),
        )


# ---------------------------------------------------------------------------
# The records each stage needs to see
# ---------------------------------------------------------------------------
def _needs_citations(doc):
    # Key presence, not truthiness: the stage is also what strips `pmids` and
    # `pmcs` off the record, and neither belongs in the index.
    return "pmids" in doc or "pmcs" in doc or any(entry.get("doi") for entry in dict_entries(doc, "citation"))


def _needs_funding(doc):
    return bool(doc.get("funding"))


def _needs_terms(doc):
    return supports_term_standardization(doc) and bool(
        doc.get("species") or doc.get("infectiousAgent") or doc.get("healthCondition")
    )


def _needs_descriptions(doc):
    # EXTRACT only mines a record for the entities it is missing, so a record
    # that already carries both taxonomy and health conditions has nothing to gain.
    if not supports_description_enrichment(doc) or not (doc.get("description") or doc.get("text")):
        return False
    return ("species" not in doc and "infectiousAgent" not in doc) or "healthCondition" not in doc


def _has_additional_type(doc):
    return any(entry.get("additionalType") for field in ("isBasedOn", "hasPart") for entry in dict_entries(doc, field))


def _needs_mdc(doc):
    return "Dataset" in as_list(doc.get("@type"))


# The pipeline, in order. Citations run first because they add funding, species
# and health conditions the later stages then standardize. mdc runs
# after post_process, so records a source drops are never looked up. Corrections
# run after the augmenting stages, once funding is final, because they match on
# funding identifiers. Catalog identifiers come last, after an uploader's
# `post_process`, so they also reach catalogs a source adds there.
#
# eligible_only keeps a mixed batch's other records, e.g. ordinary Samples, out
# of taxonomy resolution, EXTRACT and the MDC lookups.
STAGES = (
    Stage(
        "citations",
        "add_citations",
        _needs_citations,
        tracked_fields=("citation", "funding", "species", "infectiousAgent", "healthCondition"),
    ),
    Stage("funding", "standardize_funding", _needs_funding, tracked_fields=("funding",)),
    Stage(
        "terms",
        "standardize_terms",
        _needs_terms,
        eligible_only=True,
        tracked_fields=("species", "infectiousAgent", "healthCondition"),
    ),
    Stage(
        "descriptions",
        "augment_from_descriptions",
        _needs_descriptions,
        eligible_only=True,
        tracked_fields=("species", "infectiousAgent", "healthCondition"),
    ),
    Stage(
        "measurement_technique",
        "process_measurement_technique",
        lambda doc: bool(doc.get("measurementTechnique")),
        tracked_fields=("measurementTechnique", "keywords"),
    ),
    Stage(
        "nctid",
        "add_nct_measurement_techniques",
        lambda doc: bool(doc.get("nctid")),
        tracked_fields=("measurementTechnique",),
    ),
    Stage("additional_type", "curate_additional_types", _has_additional_type, tracked_fields=("isBasedOn", "hasPart")),
    Stage("topic_category", "add_topic_category", tracked_fields=("topicCategory",)),
    Stage(
        "disambiguating_description",
        "add_disambiguating_description",
        tracked_fields=("disambiguatingDescription",),
    ),
    Stage(
        "mdc",
        "add_data_citations",
        _needs_mdc,
        eligible_only=True,
        tracked_fields=("citation", "citedBy", "interactionStatistic"),
    ),
    Stage("lineage", "process_lineage", tracked_fields=("_meta.lineage",)),
    Stage("corrections", "apply_corrections", tracked_fields=("sourceOrganization",)),
    Stage(
        "catalog_identifier",
        "add_catalog_identifiers",
        lambda doc: bool(doc.get("includedInDataCatalog")),
        tracked_fields=("includedInDataCatalog",),
    ),
)

STAGE_NAMES = tuple(stage.name for stage in STAGES)


def _post_process_stage(post_process):
    """Wrap an uploader's `post_process` method as a stage.

    It runs after every augmentation but before `mdc`, `lineage`
    and `corrections`, so a source can still add, correct or drop taxonomy and
    have the lineage reflect it, and dropped records skip the MDC lookups.
    """

    def run(docs, source):
        for doc in docs:
            doc = post_process(doc)
            if doc is not None:
                yield doc

    return Stage("post_process", run)


# ---------------------------------------------------------------------------
# The pipeline
# ---------------------------------------------------------------------------
def run_pipeline(docs, source=None, skip=(), batch_size=None, post_process=None):
    """Clean each description, run `docs` through every applicable stage, then finish each document.

    Yields documents ready for MongoDB. Documents without an `_id` are dropped
    before the stages, and oversized ones at the end, each with a warning;
    everything else is validated by `check_schema` and will raise if the source
    emitted something invalid.
    """
    unknown = set(skip) - set(STAGE_NAMES)
    if unknown:
        raise ValueError(
            "Unknown pipeline stage(s) in skip_stages: %s. Known stages: %s" % (sorted(unknown), list(STAGE_NAMES))
        )

    stages = []
    skipped = {}
    for stage in STAGES:
        if stage.name in skip:
            skipped[stage.name] = "skip_stages"
        elif not stage.available(source):
            skipped[stage.name] = "no lookup data"
        else:
            stages.append(stage)

    for stage in stages:
        stage.reset()

    if post_process is not None:
        finishing_index = next(
            (i for i, stage in enumerate(stages) if stage.name in ("mdc", "lineage", "corrections")),
            len(stages),
        )
        stages.insert(finishing_index, _post_process_stage(post_process))

    logger.info("Pipeline for %s: %s", source, ", ".join(stage.name for stage in stages) or "no stages")

    batch_size = batch_size or DEFAULT_BATCH_SIZE
    started = time.monotonic()
    ran = {}
    stage_stats = {stage.name: _new_stats(stage.tracked_fields) for stage in stages}
    # Track all defined fields, not just those managed by active stages: a
    # crawler or uploader may populate a field even when its utility is skipped
    # or has no lookup file. Utility-specific stats still use active stages.
    # Each record counts once however many stages augmented it, and a value one
    # stage adds and a later one standardizes counts as a single addition.
    summary_fields = tuple(dict.fromkeys(field for stage in STAGES for field in stage.tracked_fields))
    summary = _new_stats(summary_fields)
    total = 0
    yielded = 0
    without_id = 0

    def with_ids(docs):
        # One record without an _id would otherwise fail the whole upload in a stage or in finalize
        # (mendeley's 12-12 crawl had 537 of them).
        nonlocal without_id
        for doc in docs:
            if isinstance(doc.get("_id"), str) and doc["_id"].strip():
                yield doc
                continue
            without_id += 1
            if without_id <= _MAX_LOGGED_WITHOUT_ID:
                logger.warning(
                    "Pipeline for %s: dropping a record without an _id (fields: %s)",
                    source,
                    ", ".join(sorted(doc)[:10]) or "none",
                )

    try:
        for batch in batched(with_ids(docs), batch_size):
            total += len(batch)
            for doc in batch:
                # Before the stages: EXTRACT reads, and its cache key hashes, the description as stored.
                clean_description(doc)
                # Before terms looks the source's terms up, which would make "not specified" a
                # condition ("Undifferentiated Sex") and "unknown" a taxon ("unidentified").
                drop_placeholder_terms(doc, fields=TERM_FIELDS)
            source_state = _snapshot_docs(batch, summary_fields, keyed=True)
            for stage in stages:
                applied = stage.applies(batch)
                before = _snapshot_docs(batch, stage.tracked_fields, keyed=applied)
                if applied:
                    batch = list(stage.run(batch, source))
                    ran[stage.name] = ran.get(stage.name, 0) + 1
                    after = _snapshot_docs(batch, stage.tracked_fields, keyed=True)
                else:
                    after = before
                _update_stage_stats(stage_stats[stage.name], before, after, applied=applied)
            final_state = _snapshot_docs(batch, summary_fields, keyed=True)
            _update_stage_stats(summary, source_state, final_state, applied=True)

            for doc in batch:
                doc = finalize(doc)
                if doc is not None:
                    yielded += 1
                    yield doc

            logger.info("Pipeline: %s documents processed (%s emitted)", total, yielded)
    finally:
        if without_id:
            logger.warning("Pipeline for %s dropped %s records without an _id", source, without_id)
        # Also report partial statistics when validation or upload consumption
        # stops the generator before the repository has finished.
        _log_stats(source, stages, stage_stats, summary)

    # A stage that was active but never applied had no record that needed it.
    skipped.update({stage.name: "no matching records" for stage in stages if stage.name not in ran})

    logger.info(
        "Pipeline for %s finished: %s documents, %s emitted, %s dropped without an _id, %.1fs",
        source,
        total,
        yielded,
        without_id,
        time.monotonic() - started,
    )
    logger.info("Pipeline for %s ran: %s", source, ran or "no stages")
    logger.info("Pipeline for %s skipped: %s", source, skipped or "nothing")


def finalize(doc):
    """Apply the per-document finishing touches. Returns None for oversized documents."""
    add_date(doc)
    # Before scoring, so a placeholder that gets dropped earns no completeness credit.
    drop_placeholder_terms(doc)
    add_metadata_score(doc)

    # final validation and size check
    check_schema(doc)
    doc["_id"] = doc["_id"].casefold()
    bson_size = len(bson.BSON.encode(doc))
    if bson_size >= MONGO_DOC_SIZE_LIMIT:
        logger.warning("Document %s exceeds MongoDB's size limit: %s bytes", doc["_id"], bson_size)
        return None
    return doc


def nde_upload_wrapper(func=None, *, skip=(), batch_size=None):
    """Run an uploader's `load_data` output through the upload pipeline.

    Usable bare (`@nde_upload_wrapper`) or configured
    (`@nde_upload_wrapper(skip=("descriptions",))`). Configuration also comes
    from the uploader itself, so sources that don't override `load_data` can
    still tune the pipeline:

        skip_stages       -- stage names this source should not run
        post_process(doc) -- last word on each document; return None to drop it
    """

    def decorate(load_data):
        @functools.wraps(load_data)
        def wrapper(*args, **kwargs):
            uploader = args[0] if args else None
            source = getattr(uploader, "main_source", None) or getattr(uploader, "name", None)
            skipped = set(skip) | set(_source_attr(uploader, "skip_stages") or ())
            yield from run_pipeline(
                load_data(*args, **kwargs),
                source=source,
                skip=skipped,
                batch_size=batch_size,
                post_process=_source_attr(uploader, "post_process"),
            )

        return wrapper

    return decorate(func) if callable(func) else decorate


def _source_attr(uploader, name):
    """Read a pipeline setting the source itself declares.

    Only looks at classes above biothings' own uploader base classes, so a
    setting is never picked up from whatever biothings happens to define.
    """
    for klass in type(uploader).__mro__:
        if klass.__module__.startswith("biothings"):
            return None
        if name in klass.__dict__:
            return getattr(uploader, name)
    return None
