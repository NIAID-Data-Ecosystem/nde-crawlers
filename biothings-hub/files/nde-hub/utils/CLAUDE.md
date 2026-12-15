# utils

For reading upload logs, debugging a failed upload, and clearing stored answers after a rule changes. [README.md](README.md) covers the stages, their data and settings.

## Upload logs

Each upload writes these lines to the `hub` logger:

- `Pipeline for <source>: <stages>`: the active stages, in order.
- `Pipeline: N documents processed (M emitted)`: after each batch.
- `Pipeline util stats: repository=… util=<stage> …`: per stage, and per tracked field of that stage.
- `Pipeline augmentation summary: repository=… …`: the whole pipeline, each record counted once; field lines name the stages that augmented or rewrote it.
- `Pipeline for <source> finished` / `ran` / `skipped`: totals, batches run per stage, and the reason each stage was skipped. Not written when the upload fails; the stats lines above are.

The counters are defined in the [pipeline.py](pipeline.py) docstring. Stages also log their own summaries, e.g. `Make Data Count papers: …`, `Lookup sync: …` and `EXTRACT: docs=… api_calls=… circuit_skips=…`, where `api_calls` counts requests to the EXTRACT tagger container. terms logs `Species resolution: N unstandardized, N resolved by taxon id, N by name; N names asked of MyTaxon` per batch. `terms.taxon_details` logs `UniProt taxa: N asked, N it doesn't have` per UniProt request, whichever of terms, descriptions, citations and dde called it.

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
| UniProt | a request for up to 500 taxa fails: connection errors, timeouts, 429 and 5xx after 5 attempts; other HTTP errors at once | logged; nothing stored for those taxa, which are asked again in the next batch. Until then terms keeps the entry as given, without resolving it by its name; descriptions and citations skip the mention; dde keeps the term as given |
| UniProt | it doesn't have a taxon id, or the taxon is deleted | stored. terms resolves the entry by its name instead; descriptions and citations skip the mention; dde keeps the term as given |
| BioThings ontology APIs | network error, or no JSON after 7 tries | nothing cached for the mention: descriptions skips it, citations uses the MeSH term, dde keeps the term as given |
| EXTRACT | a request fails: connection errors (nothing answers at `EXTRACT_URL`: the tagger is down, or loading its dictionary for about 40 s after it starts), timeouts and 5xx after 4 attempts (1, 2, 4 s apart); other HTTP errors at once | record skipped; asked again after 1 hour |
| EXTRACT | 3 requests in a row fail all 4 attempts (another HTTP error doesn't count) | circuit open for 5 minutes in that worker: records skipped, nothing stored. Closed again when the next upload starts |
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
| MyTaxon (terms) | a name lookup fails: connection errors, timeouts, 429 and 5xx after 5 attempts; other HTTP errors at once | logged; the batch's names not yet answered stay as given, and are asked again in the next batch |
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

## After changing a rule

- `taxon_names` (cache.db) stores the taxon each species name stands for, for 365 days, and "no taxon, or several" for 90. A change to how terms matches a name to a taxon (the code under "Resolving species the lookup DB doesn't know" in [terms.py](terms.py), and the patterns it uses) reaches stored names only when their rows expire. To apply it at once, delete the table's rows (`DELETE FROM taxon_names`) once the change runs on the hub; deleted earlier, the old code stores them again. The next uploads judge each name again, asking MyTaxon 1,000 names per request.
- Keep `species_details`. terms reads its row for a name as the taxon the name was resolved to before, which keeps matches such as GXA's "avirulent line of rice blast fungus". terms reads only rows written within 365 days, and no longer writes them (descriptions still does, for its own mentions), so a name judged again after its row is a year old can lose that match.
