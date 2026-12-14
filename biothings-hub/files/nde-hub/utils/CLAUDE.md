# utils

For reading upload logs and debugging a failed upload. [README.md](README.md) covers the stages, their data and settings.

## Upload logs

Each upload writes these lines to the `hub` logger:

- `Pipeline for <source>: <stages>`: the active stages, in order.
- `Pipeline: N documents processed (M emitted)`: after each batch.
- `Pipeline util stats: repository=… util=<stage> …`: per stage, and per tracked field of that stage.
- `Pipeline augmentation summary: repository=… …`: the whole pipeline, each record counted once; field lines name the stages that augmented or rewrote it.
- `Pipeline for <source> finished` / `ran` / `skipped`: totals, batches run per stage, and the reason each stage was skipped. Not written when the upload fails; the stats lines above are.

The counters are defined in the [pipeline.py](pipeline.py) docstring. Stages also log their own summaries, e.g. `Make Data Count papers: …` and `Lookup sync: …`.

## Failure behaviour

`run_pipeline` catches nothing: an exception from a stage or from `finalize` ends the upload, after the statistics are logged.

| Dependency | Condition | Effect |
|---|---|---|
| `pubtator_*` collections | not loaded within 10 s; the batch has PMIDs | upload fails |
| `article_ids_*` collections | not loaded within 10 s; the batch has PMC ids, citation DOIs or MDC links | upload fails |
| `mdc` collection | empty at the start of the upload | `mdc` stage skipped (debug log) |
| any lookup collection | missing, replaced or unreachable on 5 reads of a chunk | upload fails |
| cache.db | read or write error | logged; read as empty |
| PubMed EFetch | fails 7 times, 30 s apart | upload fails |
| MeSH names (E-utilities) | fails 7 times, 5 s apart | the batch's MeSH-only diseases are skipped |
| UniProt | error | the mention is skipped, or the value kept unresolved |
| BioThings ontology APIs | network error, or no JSON after 7 tries | nothing cached for the mention: descriptions skips it, citations uses the MeSH term, dde keeps the term as given |
| EXTRACT | 403 or 429 | every worker waits (5, 10, 20 … s, doubling with each 403 or 429 in a row from any worker until EXTRACT answers; at most 5 minutes at a time, or `Retry-After`) and the request is asked again on a new connection (the worker closes its own: a block can hold one connection only): `all workers wait … (N in a row`. Each warning gives `server`, `cf-ray`, `cf-mitigated`, `retry-after` and the start of the body |
| EXTRACT | a text over 15,000 bytes form-encoded (EXTRACT answered 500 or 502 at once from about 25,000) | sent in pieces split between sentences, the rows joined; a piece that fails fails the record |
| EXTRACT | a request fails: connection errors, timeouts and 5xx after 4 attempts (1, 2, 4 s apart); 403 or 429 30 minutes after its first one (`giving up`); other HTTP errors at once | record skipped; asked again after 1 hour |
| EXTRACT | 3 requests in a row fail that way | circuit open for 5 minutes in that worker: records skipped, nothing stored. Closed again when the next upload starts |
| EXTRACT | `extract_rate.lock` next to cache.db can't be opened | requests not paced across workers, and a worker's waits after a 403 or 429 hold back only itself; one warning per worker (`EXTRACT rate limit off`) |
| Crossref funders | a request fails: connection errors, timeouts, 429 and 5xx after 5 attempts (honouring `Retry-After`); other HTTP errors at once | funder kept by name, not stored |
| ROR | a request fails: connection errors, timeouts, 429 and 5xx after 5 attempts; other HTTP errors at once | funder kept with its Crossref Funder ID, as is a Crossref Funder ID the source gave; not stored |
| NIH RePORTER (funding) | a request fails: connection errors, timeouts, 429 and 5xx after 5 attempts; other HTTP errors at once | the batch's grants not yet answered: cached grants used whatever their age, otherwise left as they are; nothing stored for them |
| PubMed ESummary, Crossref works (mdc) | a chunk fails | its papers added as DOI-only entries, not stored |
| ClinicalTrials.gov (nctid) | a request fails: connection errors, timeouts, 429 and 5xx after 5 attempts; other HTTP errors at once | cached designs used whatever their age; otherwise nothing added |
| OLS (nctid) | error | name `NCIT Term <id>`, not stored |
| OLS or term URL (measurement_technique) | error | name from the CSV |
| mapping row (measurement_technique) | blank `URL` | nothing fetched; name from the CSV, no `url` or `identifier`; warning naming the source and technique |
| MyTaxon | lookup of the record's new taxa, or taxa cached over 365 days ago, fails | upload fails |
| MyTaxon | lookup of ancestors' parents fails | logged |
| text2term (terms) | error | logged; names stay unresolved |
| text2term (topic_category) | error | upload fails |
| GitHub (corrections) | error | logged; the corrections that did load are used and stored in cache.db. Only when none loaded is the stored index used whatever its age, if there is one |
| Google Sheets | any error | local file kept; warning |
| curated lookup file | missing | stage skipped (debug log) |
| curated lookup file | missing a column the stage reads | upload fails (`additional_type` without `Term Name` or `URL`: no mappings) |
| DDE schema registry | unreachable, and a record's `@type` needs a parent lookup | upload fails: `ClassRegistryUnavailable` |
| `check_schema` | invalid record | upload fails: `AssertionError: Schema validation failed [record _id=…]` |
| record without `_id` | missing, not a string, or blank | dropped before the stages: a warning for each of the first 10, then the count, also in `Pipeline for <source> finished` |
| record size | BSON of 16 MiB or more | record dropped; warning |
| record size (mdc) | more than 300 new `citedBy` entries and BSON over 15 MiB | those entries removed, the counter kept; warning |
| ClinicalTrials.gov (vivli, `clinical_trials`) | a batch request fails (as for nctid), or returns a different number of trials | upload fails |
| DDE property sheet (dde) | the request fails, or the response lacks the sheet's columns | upload fails |
