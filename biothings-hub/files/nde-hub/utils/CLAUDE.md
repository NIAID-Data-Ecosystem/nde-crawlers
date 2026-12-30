# utils

For reading upload logs, debugging a failed upload, and knowing what to redo after a change. [README.md](README.md) covers the stages, their data and settings.

## Upload logs

Each upload writes these lines to the `hub` logger:

- `Pipeline for <source>: <stages>`: the active stages, in order.
- `Pipeline: N documents processed (M emitted)`: after each batch.
- `Pipeline util stats: repository=… util=<stage> …`: per stage, and per tracked field of that stage.
- `Pipeline augmentation summary: repository=… …`: the whole pipeline, each record counted once; field lines name the stages that augmented or rewrote it.
- `Pipeline for <source> finished` / `ran` / `skipped`: totals, batches run per stage, and the reason each stage was skipped. Not written when the upload fails; the stats lines above are.

The counters are defined in the [pipeline.py](pipeline.py) docstring. Stages also log their own summaries:

- `EXTRACT: docs=… cache_hits=… api_calls=… circuit_skips=…` (descriptions, per batch): `api_calls` counts requests to the tagger.
- `Species resolution: N unstandardized, N resolved by taxon id, N by name; N names asked of MyTaxon` (terms, per batch).
- `UniProt taxa: N asked, N it doesn't have` (`terms.taxon_details`, per UniProt request, whichever of terms, descriptions, citations and dde called it).
- `Make Data Count papers: …` (mdc), `Lookup sync: …` (drive_lookups).

## Failure behaviour

`run_pipeline` catches nothing: an exception from a stage or from `finalize` ends the upload, after the statistics are logged.

"Request fails" below: `common.request` gave up, after 5 attempts on connection errors, timeouts, 429 and 5xx (honouring `Retry-After`), or at once on another HTTP error.

| Dependency | Condition | Effect |
|---|---|---|
| `pubtator_*`, `article_ids_*` collections | not loaded within 10 s, and the batch needs them: PMIDs (pubtator); PMC ids, citation DOIs or MDC links (article_ids) | upload fails |
| any lookup collection | missing, replaced or unreachable on 5 reads of a chunk, 2 s apart | upload fails |
| `mdc` collection, curated lookup file | empty or missing at the start of the upload | stage skipped (debug log) |
| curated lookup file | lacks a column the stage reads | upload fails (`KeyError`), except for the optional columns: measurement_technique's `URL` and `Field`, additional_type's `Term Name` and `URL`, nctid's `IRI` columns |
| measurement_technique row | blank `URL` | term named from the CSV, without `url` or `identifier`; warning |
| Google Sheets | unreadable, lacks a required column, or gives an empty table for a file that has rows | local file kept; warning `Lookup sync: kept the local …`. A sheet without the file's tab: skipped, no log line |
| cache.db | read or write error | logged; the read gives nothing, the write is lost |
| PubMed EFetch | fails 7 times, 30 s apart | upload fails |
| MeSH names (E-utilities) | fails 7 times, 5 s apart | the batch's MeSH-only diseases are skipped |
| UniProt | request (up to 500 taxa) fails | logged; nothing stored, so the next batch asks again. Until then terms keeps the entry as given, without resolving it by its name; descriptions and citations skip the mention; dde keeps the term as given |
| UniProt | doesn't have the taxon id, or the taxon is deleted | stored as a miss. terms resolves the entry by its name instead; the others as above |
| BioThings ontology APIs | network error, or no JSON after 7 tries | nothing cached for the mention: descriptions skips it, citations uses the MeSH term, dde keeps the term as given |
| EXTRACT | all 4 attempts (1, 2, 4 s apart) get no answer (tagger down, or loading its dictionary for about 40 s after it starts), a timeout (5 s to connect, 60 s to answer) or a 5xx; or another HTTP error, at once | record skipped; miss stored, asked again after 1 hour |
| EXTRACT | 3 requests in a row fail all 4 attempts | circuit open in that worker for 5 minutes, or until its next upload starts: records skipped, nothing stored |
| Crossref funders | request fails | funder kept by name, not stored |
| ROR | request fails | funder keeps its Crossref Funder ID; not stored |
| NIH RePORTER | request fails | the batch's grants not yet answered use their cached grant whatever its age, or else stay as they are; nothing stored |
| PubMed ESummary, Crossref works (mdc) | a chunk's request fails | its papers added as DOI-only entries, not stored |
| ClinicalTrials.gov | request fails | nctid: cached designs used whatever their age, as for a trial the answer leaves out; otherwise nothing added. vivli (`clinical_trials`): upload fails, also when the answer has a different number of trials |
| OLS, or a term URL | error | not stored. nctid names the term `NCIT Term <id>`; measurement_technique uses the name from the CSV |
| MyTaxon (lineage) | lookup fails | for the record's taxa not cached in the last 365 days: upload fails. For ancestors' parents: logged |
| MyTaxon (terms) | request fails | logged; the batch's names not yet answered stay as given, and are asked again in the next batch |
| text2term (topic_category) | error | upload fails |
| GitHub (corrections) | error | logged; the corrections that did load are used and stored. When none loaded, the stored index is used whatever its age |
| DDE schema registry | unreachable when a nested object's `@type` is not itself an expected type | upload fails: `ClassRegistryUnavailable` |
| DDE property sheet (dde) | can't be fetched, or lacks the sheet's columns | upload fails |
| `check_schema` | invalid record | upload fails: `AssertionError: Schema validation failed [record _id=…]` |
| record `_id` | missing, not a string, or blank | dropped before the stages: a warning for each of the first 10, then the count, also in `Pipeline for <source> finished` |
| record size | BSON of 16 MiB or more | dropped in `finalize`; warning |
| record size (mdc) | more than 300 new `citedBy` entries and BSON over 15 MiB | those entries removed, the counter kept; warning |

Start the tagger and wait for `healthy` in `docker ps`, on the machine it runs on, before starting uploads. Don't replace it while uploads run.

## After a change

- **What a stage stores in cache.db** reaches keys already stored only when their rows expire. To apply it at once, delete the table's rows once the change runs on the hub; deleted earlier, the old code stores them again.
- **How terms matches a species name to a taxon** (the code under "Resolving species the lookup DB doesn't know" in [terms.py](terms.py), and the patterns it uses): `DELETE FROM taxon_names`. The next uploads judge each name again, asking MyTaxon 1,000 names per request. Keep `species_details`: terms reads a name's row as the taxon the name was resolved to before, which keeps matches such as GXA's "avirulent line of rice blast fungus". It reads only rows written within 365 days and no longer writes them (descriptions still does, for its own mentions), so a name judged again after its row is a year old can lose that match.
- **The tagger** (a new dictionary, stop-list entries) reaches only texts that have no stored answer. To tag stored records again, delete their rows from `extract_species` and `extract_disease` while no upload runs, e.g. by `updated` to redo what one version of the tagger answered.
- **`article_ids.normalize_doi`**: the `article_ids` and `mdc` uploaders key their documents with it, so upload both sources again.
- **A topic file or a term label**: `topic_category.load_topics` and the labels measurement_technique fetches (a failed fetch included) have no reset. They last as long as the upload worker, which runs until the hub restarts; restart it to apply a change at once.
