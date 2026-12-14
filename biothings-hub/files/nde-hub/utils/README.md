# utils

The upload pipeline that every crawled source runs through, and the lookup data its stages read.

An uploader's `load_data` is wrapped in `nde_upload_wrapper`. Its records go through up to 13 stages
in batches of 10,000; `finalize` then validates each record, and BioThings stores it in the source's
collection in the Mongo src database (`nde_hub_src`).

1. [Where utils sits](#where-utils-sits)
2. [The pipeline](#the-pipeline)
3. [Field ownership](#field-ownership)
4. [Data the stages read](#data-the-stages-read)
5. [Finalize](#finalize)
6. [Per-source settings](#per-source-settings)
7. [Configuration](#configuration)
8. [Module map](#module-map)
9. [Adding a stage](#adding-a-stage)
10. [Adding a lookup source](#adding-a-lookup-source)

## Where utils sits

```mermaid
flowchart LR
    crawler["crawler container"] -->|"data.ndjson + release.txt"| dumper["NDEFileSystemDumper"]
    dumper --> loader["uploader load_data<br/>@nde_upload_wrapper"]
    loader --> pipeline["run_pipeline<br/>stages + finalize"]
    pipeline --> srcdb[("Mongo src db<br/>one collection per source")]
    srcdb --> build["build → Elasticsearch index"]

    lookupsrc["lookup sources<br/>pubtator, article_ids, mdc"] --> lookupdb[("Mongo src db<br/>lookup collections")]
    lookupdb -.->|"lookups.find_in"| pipeline
    pipeline -.->|"read / write"| cachedb[("cache.db<br/>SQLite")]
    sheets["Google Sheets"] -.->|"drive_lookups"| files["curated lookup files"]
    files -.-> pipeline
    pipeline -.->|"requests"| apis["external APIs"]
```

| Base class ([nde.py](../hub/dataload/nde.py)) | ES mapping | Sources |
|---|---|---|
| `NDESourceUploader` | resource mapping | most sources |
| `NDESourceSampleUploader` | Sample mapping | bacdive, bei, biosample, ceirr, ncbi_geo (GSM), usidnet |
| `NDECombinedUploader` | both, merged | hubmap, node, vdj |

- All three wrap `load_data` in `nde_upload_wrapper`. biostudies uses BioThings' `ParallelizedSourceUploader` with the same decorator.
- The lookup sources ([pubtator](../hub/dataload/sources/pubtator), [article_ids](../hub/dataload/sources/article_ids), [mdc](../hub/dataload/sources/mdc)) subclass BioThings' `BaseSourceUploader`; their records skip the pipeline.

## The pipeline

[pipeline.py](pipeline.py) `run_pipeline(docs, source, skip, batch_size, post_process)`:

1. Picks the active stages. A stage is left out when it is in the uploader's `skip_stages`, or when `Stage.available()` finds its lookup data missing: no lookup file after the [Sheets refresh](#curated-lookup-files), or an empty lookup collection.
2. Calls each active stage's `reset()`, which clears that module's in-process caches. Caches with no reset (`topic_category.load_topics`, the corrections index) last as long as the BioThings worker process, which also runs later uploads.
3. Inserts the uploader's `post_process` before the first active stage of `mdc`, `lineage` and `corrections`, or at the end when none is active.
4. Drops records without an `_id` (a warning for each of the first 10, then the count). For each batch of 10,000 records, runs `validate.clean_description` on each record (joins a list description, strips HTML), so the descriptions stage reads the description as it is stored; then runs each active stage whose `applies(batch)` is true: any record in the batch needs it. `terms`, `descriptions` and `mdc` then pass only their eligible records to their module.
5. Runs `finalize` on each record and yields it.
6. Logs statistics in a `finally` block, so a failed upload logs them too.

`Stage` imports its module, `utils/<name>.py`, at the start of the first upload that doesn't skip the stage. text2term (topic_category), rdflib (measurement_technique) and Biopython (citations) load then, not when `pipeline.py` is imported.

```mermaid
flowchart TD
    records(["records from load_data"]) --> batch["batch of 10,000"]
    subgraph before["before post_process"]
        citations["1 citations"] --> funding["2 funding"] --> terms["3 terms"] --> descriptions["4 descriptions"]
        descriptions --> mt["5 measurement_technique"] --> nctid["6 nctid"] --> at["7 additional_type"]
        at --> tc["8 topic_category"] --> dd["9 disambiguating_description"]
    end
    subgraph after["after post_process"]
        mdc["10 mdc"] --> lineage["11 lineage"] --> corrections["12 corrections"] --> ci["13 catalog_identifier"]
    end
    batch --> citations
    dd --> pp(["post_process<br/>uploader, optional"])
    pp --> mdc
    ci --> finalize["finalize, per record"]
    finalize --> stored[("source collection")]
    classDef data stroke-dasharray: 5 5
    class mt,nctid,at,tc,dd,mdc,ci data
```

Dashed: skipped for the whole upload when its lookup file or collection is missing.

Order rules, from the comment above `STAGES`:

- `citations` runs first: it adds funding, species and health conditions that later stages standardize.
- `mdc` runs after `post_process`, so records a source drops are never looked up.
- `corrections` runs after the augmenting stages, once funding is final: it matches on funding identifiers.
- `catalog_identifier` runs last, so it also reaches catalogs a source adds in `post_process`.

### Stages

| # | Stage → entry point | Runs on a batch when a record has | Lookup data | Does |
|---|---|---|---|---|
| 1 | [`citations`](citations.py) → `add_citations` | a `pmids` or `pmcs` key, or a `citation[].doi` | `pubtator_*`, `article_ids_*` ‡ | Resolves PMC ids and DOIs to PMIDs; adds each paper's PubMed citation and grants, and the PubTator species and diseases the record's text mentions; removes `pmids` and `pmcs` |
| 2 | [`funding`](funding.py) → `standardize_funding` | `funding` | — | Replaces a grant whose identifier is an NIH project or contract number with NIH RePORTER's grant, keeping `fromPMID` on a PubMed grant; names the funders of grants without an identifier, other than PubMed grants, through Crossref, keeping identifiers the source gave; replaces a funder's Crossref Funder ID with the ROR id of the organization ROR lists it on, adding that organization's parent as `parentOrganization`, and a Crossref Funder ID the source gave, on any grant RePORTER didn't replace, with its ROR id, so a funder isn't listed under both; drops a grant listed earlier (the same entry, or the same identifier and URL) |
| 3 | [`terms`](terms.py) → `standardize_terms` | `species`, `infectiousAgent` or `healthCondition` ¹ | — | Replaces values with cached standard terms; resolves new species through UniProt or text2term; moves taxa between `species` and `infectiousAgent` by classification |
| 4 | [`descriptions`](descriptions.py) → `augment_from_descriptions` | a `description`, and no taxonomy or no `healthCondition` ² | — | Mines the description, and a record's unindexed `text`, with EXTRACT, in pieces of at most 15,000 bytes as sent, split between sentences; keeps mentions that match a UniProt taxon or an ontology term |
| 5 | [`measurement_technique`](measurement_technique.py) → `process_measurement_technique` | `measurementTechnique` | `<source>.csv` † | Replaces repository technique names with curated terms; `DELETE` drops a name; a `Field` column routes a name to `keywords` or another field |
| 6 | [`nctid`](nctid.py) → `add_nct_measurement_techniques` | `nctid` | `nctid.csv` † | Adds NCIT techniques for the trial's ClinicalTrials.gov study design: intervention model, allocation and masking, or for an observational trial its model, patient registry and time perspective |
| 7 | [`additional_type`](additional_type.py) → `curate_additional_types` | an `isBasedOn` or `hasPart` entry with `additionalType` | `<source>.tsv` † | Replaces `additionalType` labels with curated terms; `DELETE` removes the label |
| 8 | [`topic_category`](topic_category.py) → `add_topic_category` | — (every batch) | `<source>.json` † | Adds GPT-assigned topics mapped to EDAM |
| 9 | [`disambiguating_description`](disambiguating_description.py) → `add_disambiguating_description` | — (every batch) | `<source>.csv` † | Sets the curated summary for the record's `_id` |
| – | `post_process` (uploader method) | — (every batch) | — | Source-specific; returns the record, or `None` to drop it |
| 10 | [`mdc`](mdc.py) → `add_data_citations` | `@type` `Dataset` | `mdc` †, `article_ids_doi` ‡ | Adds Make Data Count links: Primary papers to `citation`, Secondary to `citedBy`, and a reuse `interactionStatistic` |
| 11 | [`lineage`](lineage.py) → `process_lineage` | — (every batch) | — | Sets `_meta.lineage`, a `{taxon, parent_taxon}` pair for each of the record's taxa and their ancestors, for the taxonomy browser |
| 12 | [`corrections`](corrections.py) → `apply_corrections` | — (every batch) | — | Adds curated `sourceOrganization` entries, matched by `_id` or funding identifier |
| 13 | [`catalog_identifier`](catalog_identifier.py) → `add_catalog_identifiers` | `includedInDataCatalog` | `catalog_identifier_lookup.tsv` † | Sets each catalog's `identifier` from its `name` |

† Missing: the stage is skipped for the whole upload. ‡ Not loaded: a batch that needs it fails the upload.<br>
¹ Not for a Sample without `additionalType: BioSample` (`common.supports_term_standardization`).<br>
² Only Dataset, DataCollection, ResourceCatalog, or a BioSample Sample (`common.supports_description_enrichment`).

## Field ownership

| Field | Changed by, in order | Change |
|---|---|---|
| `pmids`, `pmcs` | citations | read, then removed from every record in the batch |
| `citation` | citations, mdc | citations appends the PubMed citation, merges the record's own entry for the same paper (DOI or PMID match) into it, without `fromPMID`, and drops non-object entries; mdc appends Primary papers when the record has no citation |
| `citedBy` | mdc | Secondary papers appended; removed again when the record gains more than 300 and its BSON exceeds 15 MiB |
| `interactionStatistic` | mdc | one reuse counter appended when the record has Secondary links |
| `funding` | citations, funding | citations appends PubMed grants and names their funders; funding replaces NIH grants with RePORTER's grant, names other funders through Crossref and ROR and drops repeated grants |
| `species`, `infectiousAgent` | citations, terms, descriptions | citations adds PubTator taxa the record doesn't already list by name; terms standardizes and moves values by classification; descriptions adds EXTRACT taxa |
| `healthCondition` | citations, terms, descriptions | citations adds PubTator diseases the record doesn't already list by name; terms replaces values found in `health_condition_terms`; descriptions adds EXTRACT diseases, removes incompatible ones, and standardizes the source's uncurated ones without `fromEXTRACT`; of two entries with the same identifier, the source's is kept over PubTator's, and PubTator's over EXTRACT's |
| `measurementTechnique` | measurement_technique, nctid | names replaced by curated terms; NCIT terms appended |
| `keywords`, other fields named in `Field` (e.g. `variableMeasured`) | measurement_technique | a row's `Field` routes the value there: `keywords` gets the name, any other field the term; only `keywords` is tracked |
| `isBasedOn`, `hasPart` | additional_type | each entry's `additionalType` replaced or removed |
| `topicCategory` | topic_category | EDAM terms appended; a single term object becomes a list |
| `disambiguatingDescription` | disambiguating_description | overwritten |
| `_meta.lineage` | lineage | set; removed from ineligible records and from records with no numeric taxon id |
| `sourceOrganization` | corrections | entries appended, with `correctionApproved` |
| `includedInDataCatalog` | catalog_identifier | `identifier` overwritten |
| `date`, `dateModified` | finalize: `add_date` | see [Finalize](#finalize) |
| term fields, `spatialCoverage` | finalize: `drop_placeholder_terms` | placeholder entries removed; a `spatialCoverage` entry with `geo`, `identifier` or `alternateName` loses only its `name` |
| `_meta.completeness`, `_meta.*_fields` | finalize: `add_metadata_score` | set |
| `description` | `clean_description`, before the stages | lists joined, HTML stripped; `<br>` and a closing block tag (`p`, `div`, `h1`–`h6`, `li`, table cells, …) become line breaks |
| `_id` | finalize | casefolded |

`post_process` can change any field.

| Property on an added value | Set by |
|---|---|
| `fromPMID: true` | citations: citations with no record entry merged in, grants, PubTator terms the record didn't list; funding keeps it on a PubMed grant it replaces |
| `fromEXTRACT: true` | descriptions: terms EXTRACT found in the description |
| `fromNCT: true` | nctid |
| `fromGPT: true` | topic_category |
| `fromMDC: true` | mdc: papers and the counter |
| `originalName` | terms, descriptions, measurement_technique, additional_type: the mention or label a term was resolved from |

A field whose values all carry one of `validate.AUGMENTED_FLAGS` (the five `from*` flags) earns no completeness score. `scores.py`'s augmentable fields with any flagged value are listed in `_meta.required_augmented_fields` / `_meta.recommended_augmented_fields`.

## Data the stages read

```mermaid
flowchart LR
    subgraph upstream["Upstream"]
        pubfiles["PubTator3 files<br/>NCBI"]
        idfiles["PMID / PMCID / DOI files<br/>Europe PMC, NCBI"]
        bq["Make Data Count<br/>BigQuery"]
        apis["external APIs"]
        sheets["Google Sheets"]
        curators["curators"]
        ghrepo["nde-metadata-corrections<br/>GitHub"]
    end
    subgraph stores["Stores"]
        pt[("pubtator_species<br/>pubtator_disease")]
        ai[("article_ids_doi<br/>article_ids_pmcid")]
        mdccol[("mdc")]
        cachedb[("cache.db")]
        hostfiles["lookup files<br/>on the hub host"]
        repofiles["lookup files<br/>in utils/"]
    end
    subgraph readers["Read by"]
        r_cit["citations"]
        r_mdc["mdc"]
        r_api["funding, terms, descriptions,<br/>measurement_technique, nctid, lineage"]
        r_host["measurement_technique, nctid,<br/>topic_category,<br/>disambiguating_description"]
        r_repo["additional_type,<br/>catalog_identifier"]
        r_corr["corrections"]
    end
    pubfiles -->|"pubtator source"| pt
    idfiles -->|"article_ids source"| ai
    bq -->|"mdc source"| mdccol
    apis -->|"answers, stored by the stages"| cachedb
    curators --> sheets
    sheets -->|"drive_lookups"| hostfiles
    curators --> hostfiles
    curators --> repofiles
    ghrepo -->|"index, stored by corrections"| cachedb
    pt --> r_cit
    ai --> r_cit
    ai --> r_mdc
    mdccol --> r_mdc
    cachedb --> r_cit
    cachedb --> r_mdc
    cachedb --> r_api
    hostfiles --> r_host
    repofiles --> r_repo
    cachedb --> r_corr
```

### cache.db

[cache.py](cache.py): every API answer the stages keep between uploads, in `/data/nde-hub/standardizers/cache.db`.

- One table per `Cache("<table>")`, with rows `(key PRIMARY KEY, value, updated)`. `value` is JSON, or NULL for a miss: the question was asked and got no answer. `updated` is the write time in epoch seconds.
- `put_many` stores answers; an answer replaces a miss. `miss_many` records misses; a miss replaces only an expired answer.
- Expiry is set per table: `Cache("<table>", max_age=…, miss_age=…)`, in seconds, default 365 days for answers and 90 days for misses; `None` never expires. `get_many` and `misses` read only rows within that age, so an older row is asked again. `get_many(keys, any_age=True)` reads answers of any age (the fallback of nctid when ClinicalTrials.gov fails, of funding when RePORTER fails, and of corrections when GitHub gives nothing).
- `items()` returns answers of any age: `terms` builds its in-memory lookup from them and fetches nothing itself.
- `normalize=True` (the default) lower-cases and strips keys on write and read.
- Reads go to the file every time; a row one worker writes is seen by the next read. Exception: `terms` loads `pubtator_species_terms` and `health_condition_terms` into memory once per upload, so it misses rows written later in that upload.
- One connection per process and thread, WAL journal, 60 s busy timeout. Keep the file on local disk: WAL does not work over a network filesystem.
- Read and write errors are logged and read as empty.

| Table | Key | Value | Written by | Read by | Misses, expiry |
|---|---|---|---|---|---|
| `pubmed_efetch` | PMID | `{citation, funding}` from EFetch | citations | citations | no misses; fetched again after 90 days |
| `mesh_names` | MeSH id | names, preferred first | citations | citations | miss: ESearch reports the id not found; asked again after 90 days. Answers 365 days |
| `pubtator_species_terms` | mention ᴺ | species term | citations | citations, terms | 365 days (`terms` reads every row) |
| `health_condition_terms` | mention ᴺ or ontology id | condition term | citations, descriptions | citations, terms, descriptions | 365 days (`terms` reads every row) |
| `species_details` | species name ᴺ | UniProt term with lineage and classification | terms, descriptions | terms, descriptions | miss: the name resolved to nothing; asked again after 90 days. Answers 365 days |
| `taxon_details` | taxon id | UniProt details | descriptions | descriptions | miss: permanent UniProt failure; asked again after 90 days. Answers 365 days |
| `extract_species`, `extract_disease` | record `_id`, lower-cased, `#` and the first 16 hex digits of the SHA-1 of the text EXTRACT reads, whitespace collapsed | EXTRACT TSV response | descriptions | descriptions | miss: failed request; asked again after 1 hour. Answers never expire: edited text gets a new key. Written at the end of each 5,000 records, and at least once a minute while EXTRACT is being asked |
| `description_species_rejects` | mention + candidate taxon ids | misses only | descriptions | descriptions | asked again after 90 days |
| `health_condition_rejects` | mention ᴺ or ontology id | misses only | descriptions | descriptions | asked again after 90 days |
| `pubtator_rejects` | MeSH or taxon id + mention ᴺ | misses only: the PubTator term doesn't match the mention | citations | citations | asked again after 90 days |
| `nih_grants` | grant id, spaces removed, lower-cased | `MonetaryGrant` | funding | funding | miss: RePORTER has no project for the NIH project or contract number; asked again after 90 days. Answers 365 days; older ones used when RePORTER fails |
| `crossref_funders` | funder name | `Organization`, with the ROR id when ROR lists the Crossref Funder ID | `funding.standardize_funder` (funding, citations) | same | a name with no match is stored as a name-only answer; Crossref and ROR errors are not stored. 365 days |
| `ror_funder_ids` | Crossref Funder ID | ROR id and parent name of the organization listing it | `funding._ror` (funding, citations) | same | miss: ROR lists no organization; asked again after 90 days. ROR errors are not stored. Answers 365 days |
| `taxon_lineage` | taxid | ancestor taxids | lineage | lineage | fetched again after 365 days |
| `taxon_parent` | taxid | parent taxid, or null | lineage | lineage | fetched again after 365 days |
| `trial_designs` | NCT id | `designModule` | nctid | nctid | fetched again after 30 days; older rows used when ClinicalTrials.gov fails or leaves the trial out |
| `ols_labels` | term IRI | OLS label | `common.ols_label` (nctid, measurement_technique) | same | failures not stored. 365 days |
| `corrections_index` | `index` | the corrections index: record ids and funding patterns with their organizations | corrections | corrections | built again from GitHub after 1 day; the stored one is used when GitHub gives nothing |
| `pubmed_summaries` | PMID ᴺ | ESummary description | mdc | mdc | no misses. 365 days |
| `crossref_works` | DOI ᴺ | Crossref description | mdc | mdc | miss: Crossref has no work; asked again after 90 days. Answers 365 days |

ᴺ normalized key.

### Lookup collections

Hub sources load these into the Mongo src database. Stages read them through [lookups.py](lookups.py).

| Collection | Source, schedule | Upstream | Document | Read by | Not loaded |
|---|---|---|---|---|---|
| `pubtator_species`, `pubtator_disease` | `pubtator`, Mondays 06:00 | NCBI PubTator3 `species2pubtator3.gz`, `disease2pubtator3.gz` (HTTPS) | `_id`: PMID (int); `annotations`: `[{id, mentions}]` | citations | a batch with PMIDs fails: `Lookup collection … is not loaded; dump and upload the pubtator source` |
| `article_ids_doi` | `article_ids`, Tuesdays 06:00 | Europe PMC `PMID_PMCID_DOI.csv.gz` (plain HTTP) | `_id`: DOI, normalized; `pmid`, `pmcid` | citations, mdc | a batch with citation DOIs or MDC links fails: `… dump and upload the article_ids source` |
| `article_ids_pmcid` | `article_ids`, Tuesdays 06:00 | NCBI `PMC-ids.csv.gz` (HTTPS) | `_id`: PMCID; `pmid` | citations | a batch with PMC ids fails (same message) |
| `mdc` | `mdc`, 3rd of the month 12:00 | Make Data Count release table in BigQuery | `_id`: `dataset_key\|publication_doi\|citation_type`; link fields; index on `dataset_key` | mdc | the `mdc` stage is skipped |

- An id listed with different PMIDs has `pmid: null` and a `pmids` list; it resolves to nothing.
- The `mdc` dumper is disabled unless `MDC_GOOGLE_CREDENTIALS` is set. It dumps the newest release at or after `mdc.MIN_RELEASE`, when that is newer than the last uploaded release.
- A successful dump queues its source's upload.
- `lookups.ready(name, wait=0)`: true when the collection holds a document. With `wait`, checks every second for up to `wait` seconds; citations and `article_ids` wait 10 s.
- `lookups.find_in(name, field, values, projection=None)`: queries 5,000 values at a time. Each query runs between two reads of the collection's UUID. When the collection was missing or replaced (an upload's renames) or the connection dropped, the chunk is read again: 5 attempts, 2 s apart, then `RuntimeError: Lookup collection … was missing, replaced or unreachable during every read`.

```mermaid
sequenceDiagram
    participant H as hub scheduler
    participant D as dumper
    participant U as uploader
    participant M as Mongo src db
    participant S as stage (lookups.find_in)
    H->>D: dump on SCHEDULE
    D->>D: download what changed since the last dump
    D->>H: mark the source pending upload
    H->>U: upload
    U->>M: write the temp collection
    U->>M: rename live to archive, temp to live
    loop each chunk of 5,000 values
        S->>M: collection UUID
        S->>M: find documents whose field is in the chunk
        S->>M: collection UUID again
        alt UUID missing or changed, or connection dropped
            S->>S: wait 2 s, read the chunk again (5 attempts)
        end
    end
```

### Curated lookup files

| Stage | File | Format | Refreshed from |
|---|---|---|---|
| measurement_technique | `/data/nde-hub/standardizers/measurement_technique_lookup/<source>.csv` | CSV: `Repository Technique`, `Manually Mapped Term`, `Ontology`, `URL`, optional `Field` | "mt mappings" sheet: tab `<source>_new`, or the tabs in `drive_lookups.MEASUREMENT_TECHNIQUE_TABS` |
| nctid | `/nvme/nde-hub/standardizers/nctid_lookup/nctid.csv` | CSV: `studytype`, `studymodel`, `designmodel`, `designmethod`, `IRI`, `IRI.1`, `IRI.2` | "NCT combo mappings" sheet, first tab |
| disambiguating_description | `/data/nde-hub/disambiguating_descriptions/<source>.csv` | CSV: `_id`, `Processed Summary` | immport only: "GPT Summary Generation" sheet, `ImmPort` tab |
| topic_category | `/data/nde-hub/topic_categories/<source>.json` | JSON: `[{"<_id>": ["<topic>", …]}]` | — (EDAM ontology cached in `topic_categories/cache`) |
| additional_type | [`additional_type_lookup/<source>.tsv`](additional_type_lookup) | TSV: `Repository Label`, `Term Name`, `Ontology`, `URL` | — (this repo) |
| catalog_identifier | [`catalog_identifier_lookup.tsv`](catalog_identifier_lookup.tsv) | TSV: `Catalog Name`, `Identifier` | — (this repo) |
| corrections | GitHub `NIAID-Data-Ecosystem/nde-metadata-corrections`, `collections_corrections_production` and `_staging` | `<name>_records.txt` (record URLs) + `<name>_correction.json` (`sourceOrganization`, `fundingIdentifiers`, `approved`) | — (index kept for a day in cache.db, `corrections_index`) |

- A missing file skips its stage, with a debug log only. A file missing a column the stage reads fails the upload, except `additional_type`'s `Term Name` and `URL`: without them it maps nothing.
- `DELETE` in `Manually Mapped Term` (measurement_technique) or `Term Name` (additional_type) removes the value.
- A measurement_technique row with a blank `URL` maps to its `Manually Mapped Term` with no `url` or `identifier`, and logs a warning naming the row.

[drive_lookups.py](drive_lookups.py) refreshes the three sheet-backed files at the start of every upload, from `Stage.available()`:

- Off unless `GOOGLE_SERVICE_ACCOUNT_FILE` and `LOOKUP_SPREADSHEETS` are set. The service account needs Viewer access to the sheets.
- Reads the tabs through the Sheets API and converts them to the file's columns. Replaces the file atomically (`.tmp`, then `os.replace`), and only when its text changed.
- Keeps the local file and logs `Lookup sync: kept the local …` when the sheet can't be read, lacks a required column, or gives an empty table for a file that has rows. A configured sheet without the file's tab is skipped without a log line. Never raises.

```mermaid
flowchart TD
    start["Stage.available(source)"] --> hascol{"stage has a<br/>lookup collection?"}
    hascol -- yes --> loaded{"collection has<br/>a document?"}
    loaded -- yes --> active["stage active"]
    loaded -- no --> skipped["stage skipped:<br/>no lookup data"]
    hascol -- no --> haspath{"stage has a<br/>lookup file?"}
    haspath -- no --> active
    haspath -- yes --> refresh["drive_lookups.refresh(stage, path)"]
    refresh --> configured{"sheet configured<br/>and its tab exists?"}
    configured -- no --> exists
    configured -- yes --> read["read tabs, convert<br/>to the file's columns"]
    read --> usable{"readable, required columns,<br/>not empty?"}
    usable -- no --> warn["warning: kept the local file"] --> exists
    usable -- yes --> changed{"text differs<br/>from the file?"}
    changed -- yes --> write["write .tmp, os.replace"] --> exists
    changed -- no --> exists
    exists{"file exists?"} -- yes --> active
    exists -- no --> skipped
```

### External services

| Service | Endpoint | Used by | Answers kept in | Setting |
|---|---|---|---|---|
| NCBI E-utilities EFetch, through Biopython | `eutils.ncbi.nlm.nih.gov` | citations | `pubmed_efetch` | `GEO_EMAIL`, `GEO_API_KEY` |
| NCBI E-utilities ESearch + ESummary, `db=mesh`, through Biopython | `eutils.ncbi.nlm.nih.gov` | citations (MeSH names) | `mesh_names` | `GEO_EMAIL`, `GEO_API_KEY` |
| NCBI E-utilities ESummary, `db=pubmed` | `eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi` | mdc | `pubmed_summaries` | `GEO_EMAIL`, `GEO_API_KEY` |
| Crossref works | `api.crossref.org/works` | mdc | `crossref_works` | `GEO_EMAIL` as `mailto` |
| Crossref funders | `api.crossref.org/funders` | funding, citations | `crossref_funders` | `NDE_CONTACT_EMAIL` as `mailto` and in the User-Agent |
| ROR | `api.ror.org/v2/organizations` | funding, citations | `crossref_funders`, `ror_funder_ids` | — |
| NIH RePORTER | `api.reporter.nih.gov/v2/projects/search` | funding | `nih_grants` | — |
| UniProt taxonomy | `rest.uniprot.org/taxonomy/<id>` | terms, descriptions, citations, dde | `species_details`, `taxon_details`, `pubtator_species_terms` | — |
| BioThings ontology APIs (MONDO, HPO, DOID, NCIT), through `terms.query_condition` | `biothings.transltr.io` | citations, descriptions, dde | `health_condition_terms`, `health_condition_rejects`, `pubtator_rejects` | `NDE_CONTACT_EMAIL` in the User-Agent |
| EXTRACT | `tagger.jensenlab.org/GetEntities` | descriptions | `extract_species`, `extract_disease` | `NDE_CONTACT_EMAIL` in the User-Agent; `EXTRACT_MAX_REQUESTS_PER_SECOND` |
| MyTaxon, through `biothings_client` | taxon client | lineage | `taxon_lineage`, `taxon_parent` | — |
| ClinicalTrials.gov API v2 | `clinicaltrials.gov/api/v2/studies` | nctid; `clinical_trials` (vivli) | `trial_designs` (nctid only) | — |
| EBI OLS4 | `www.ebi.ac.uk/ols4/api/terms` | nctid (NCIT names), measurement_technique (term labels), through `common.ols_label` | `ols_labels` | — |
| Term URLs, through rdflib | each row's `URL` | measurement_technique | in-process | — |
| text2term ontology caches | NCBITaxon OWL, EDAM OWL | terms, topic_category | `cache/ncbitaxon` in the working directory; `topic_categories/cache` | — |
| DDE schema registry | `discovery.biothings.io/api/registry` | `check_schema`, through `schema_types` | in-process | — |
| DDE property sheet (Google Sheets CSV export) | `docs.google.com` | dde | in-process | — |
| GitHub API | `api.github.com` | corrections | `corrections_index` | `token` |
| Google Sheets API | `sheets.googleapis.com` | drive_lookups | the lookup files | `GOOGLE_SERVICE_ACCOUNT_FILE`, `LOOKUP_SPREADSHEETS` |
| Google BigQuery | project `ds-make-data-count` | `mdc` dumper | dump files | `MDC_GOOGLE_CREDENTIALS` |

## Finalize

`pipeline.finalize(doc)`, on every record, in order:

1. `validate.add_date`: sets `date` to the latest of `date`, `dateCreated`, `dateModified`, `datePublished` and `distribution[].dateModified`, ignoring future dates; removes `date` when there are none. `YYYY` and `YYYY-MM` values stay as they are. Fills a missing `dateModified` from `distribution`.
2. `validate.drop_placeholder_terms`: removes entries named like `unknown`, `n/a` or `not specified` from `species`, `infectiousAgent`, `healthCondition`, `measurementTechnique` and `spatialCoverage` (a `spatialCoverage` entry with `geo`, `identifier` or `alternateName` loses only its `name`); removes a field left empty.
3. `validate.add_metadata_score`: writes `_meta.completeness` and the `_meta.*_fields` lists, from the required and recommended fields in [scores.py](../scores.py) for the record's `@type`.
4. `validate.check_schema`: collects every issue, then raises one `AssertionError`. Checks `_id`, `@type` and `url`; `includedInDataCatalog`, each item with `archivedAt`; the `@type` of nested objects (`author`, `funding`, `citation`, the term fields, …), accepting subtypes; `conditionsOfAccess` and a Sample's `creativeWorkStatus` against their allowed values; no `version`.
5. Casefolds `_id`.
6. Drops the record, with a warning, when its BSON is 16 MiB or more.

[schema_types.py](schema_types.py) resolves subtypes: it asks `discovery.biothings.io/api/registry/<registry>/<curie>` for a class's `parent_classes` and caches the answer for the process. An exact type match needs no request; a failed request is not cached.

## Per-source settings

| Setting on the uploader | Effect | Used by |
|---|---|---|
| `skip_stages = ("descriptions",)` | the listed stages don't run; an unknown name raises `ValueError` | gxa |
| `post_process(self, doc)` | runs after stage 9, before the first active of `mdc`, `lineage`, `corrections`; return the record, or `None` to drop it | bei, biosample, covid_radx, pdb |
| its own `load_data`, decorated `@nde_upload_wrapper` | parses the records before the pipeline | biostudies, dde, figshare, immunespace, ncbi_geo, qiita, vivli, zenodo |

Helpers that uploaders call directly, outside the stages:

| Helper | Does | Called by |
|---|---|---|
| `citations.standardize_fields` | replaces PMID stubs in `isBasedOn`, `isBasisFor`, `citedBy`, `isPartOf`, `hasPart` with PubMed citations | dde |
| `dde.handle_dde_docs` | standardizes DDE terms that carry an ontology URL | dde |
| `clinical_trials.load_ct_wrapper` | adds ClinicalTrials.gov contacts and officials to `creator` | vivli |
| `lookups.ready`, `lookups.find_in` | reads the BioProject accessions of SRA studies from the `ncbi_sra` collection | qiita |
| `sex.add_sex`, `sex.extract_sex` | normalizes free-text sex to Male, Female or Intersex | biosample, ncbi_geo |
| `common.iter_ndjson`, `common.retry` | reads `data.ndjson`; retry decorator | uploaders, dumpers |

## Configuration

Settings that utils and the lookup sources read from `config` ([config.py](../config.py)). Put secrets in `config_local.py`, which git ignores. The `/data/nde-hub` defaults follow the `DATA_FOLDER` environment variable.

| Setting | Used by | Default |
|---|---|---|
| `GEO_EMAIL`, `GEO_API_KEY` | citations, mdc: NCBI E-utilities email and key; Crossref `mailto` | none: set them in `config_local.py`. `mdc` imports them, and `Stage.available()` imports `mdc` at the start of every upload that doesn't skip it, so without them those uploads fail |
| `token` | corrections: GitHub API token | none: set it in `config_local.py`; corrections imports it |
| `GOOGLE_SERVICE_ACCOUNT_FILE` | drive_lookups: service-account key file | `None`: Sheets sync off |
| `LOOKUP_SPREADSHEETS` | drive_lookups: spreadsheet id per stage, keys `measurement_technique`, `nctid`, `disambiguating_description` | `{}`: Sheets sync off |
| `MDC_GOOGLE_CREDENTIALS` | `mdc` dumper: service-account key file for BigQuery | `None`: dumper disabled |
| `DATA_ARCHIVE_ROOT` | every source's dump folders, lookup sources included | `/data/nde-hub/datasources` |
| `NDE_CONTACT_EMAIL` | `common.USER_AGENT`, sent to EXTRACT, Crossref funders and the BioThings ontology APIs, and funding's Crossref `mailto` (polite pool): a project address API operators can write to | `None`: the User-Agent names the project and its URL only, and no `mailto` is sent |
| `EXTRACT_MAX_REQUESTS_PER_SECOND` | descriptions: the most EXTRACT requests a second from all upload workers together, retries included. They take turns through `extract_rate.lock`, next to `cache.DB_PATH`, which also holds the wait every worker keeps after a 403 or 429, and how many came in a row. tagger.jensenlab.org answers 403 when the hub sends too fast: one upload alone sends about 4.9 a second. A 403 can also hold one kept-alive connection only, so the worker that gets one reconnects | `3`; `0` or `None` turns the pacing off, not the waits after a 403 or 429 |

Paths set in the modules: `cache.DB_PATH`, `measurement_technique.LOOKUP_DIR`, `nctid.CSV_FILE`, `disambiguating_description.LOOKUP_DIR`, `topic_category.LOOKUP_DIR` and `CACHE_DIR`, `additional_type.LOOKUP_DIR`, `catalog_identifier.LOOKUP_FILE`.

## Module map

| Role | Modules |
|---|---|
| Pipeline | [`__init__`](__init__.py) (exports `nde_upload_wrapper`, `run_pipeline`, `finalize`, `STAGE_NAMES`, `iter_ndjson`, `retry`, `as_list`), [`pipeline`](pipeline.py), [`common`](common.py) |
| Stages | `citations`, `funding`, `terms`, `descriptions`, `measurement_technique`, `nctid`, `additional_type`, `topic_category`, `disambiguating_description`, `mdc`, `lineage`, `corrections`, `catalog_identifier` |
| Stage helpers | [`term_matching`](term_matching.py): whole-word mention matching for citations and descriptions. [`taxonomy`](taxonomy.py): host or infectious agent, from a UniProt lineage |
| Data access | [`cache`](cache.py): cache.db. [`lookups`](lookups.py): Mongo lookup collections. [`article_ids`](article_ids.py): DOI and PMCID to PMID. [`drive_lookups`](drive_lookups.py): Sheets sync |
| Finalize | [`validate`](validate.py), [`schema_types`](schema_types.py), [`../scores.py`](../scores.py) |
| Called by uploaders | [`dde`](dde.py), [`clinical_trials`](clinical_trials.py), [`sex`](sex.py) |
| Called by the build | [`combine`](combine.py): `identifier_deduplication`'s `combine_fields` keeps both records' `author` and `funding` entries, one per name without degrees or NIH core project number |
| Data files | [`additional_type_lookup/`](additional_type_lookup), [`catalog_identifier_lookup.tsv`](catalog_identifier_lookup.tsv) |

Imports between modules. Dotted: imported inside a function. Nearly every module also imports `common`; those edges are left out.

```mermaid
flowchart LR
    init["__init__"] --> pipeline
    pipeline --> validate
    validate --> schema_types
    validate --> scores["../scores.py"]
    pipeline -.-> lookups
    pipeline -.-> drive_lookups

    subgraph stagemods["stage modules"]
        citations
        funding
        terms
        descriptions
        measurement_technique
        nctid
        additional_type
        topic_category
        disambiguating_description
        mdc
        lineage
        corrections
        catalog_identifier
    end

    pipeline -.-> stagemods
    citations --> funding
    citations --> terms
    citations --> term_matching
    citations --> article_ids
    citations --> lookups
    descriptions --> terms
    descriptions --> term_matching
    descriptions --> taxonomy
    terms --> taxonomy
    mdc --> article_ids
    mdc --> lookups
    article_ids --> lookups
    citations --> cache
    descriptions --> cache
    terms --> cache
    funding --> cache
    lineage --> cache
    nctid --> cache
    corrections --> cache
    common --> cache
    mdc --> cache
    drive_lookups -.-> measurement_technique
    drive_lookups -.-> nctid
    drive_lookups -.-> disambiguating_description
    dde --> terms
```

## Adding a stage

1. Write `utils/<name>.py` with an entry point that takes `(docs, source)`, the batch and the source name, and returns or yields the records. The module may also define:
   - `lookup_file(source)`: the path of its curated file. The stage is skipped for the upload when the file is missing.
   - `COLLECTION`: the name of its lookup collection. The stage is skipped for the upload while the collection is empty.
   - `reset_caches()`: clears the module's in-process caches at the start of each upload.
2. Add a `Stage("<name>", "<entry point>", ...)` to `STAGES` in `pipeline.py`, after the stages whose output it reads and before those that read its output:
   - `needs`: a record predicate. The stage runs on a batch when any record satisfies it; without one, on every batch.
   - `eligible_only=True`: the entry point gets only the records that satisfy `needs` and changes them in place, as for `terms`, `descriptions` and `mdc`.
   - `tracked_fields`: the fields it changes, for the statistics.
   - `post_process` goes before the first active stage named in the tuple in `run_pipeline` (`("mdc", "lineage", "corrections")`). A stage that must see `post_process`'s output needs its name in that tuple.
3. Fetch JSON APIs with `common.request_json`: 5 attempts, backing off on connection errors, 429 and 5xx (honors `Retry-After`). Keep the answers in a `Cache("<table>")`. Set `max_age` or `miss_age` when the defaults (365 and 90 days) don't fit the source, as for `pubmed_efetch` and `trial_designs`.
4. Mark values the stage adds with a `from…: True` flag. Add the flag to `validate.AUGMENTED_FLAGS` when completeness should treat them as augmented.
5. Add new fields to the mapping in [nde.py](../hub/dataload/nde.py), and to `check_schema` when they hold typed objects.
6. Add the stage to this README and to the stage table in the [new-source skill](../../../../.claude/skills/new-source/SKILL.md).

## Adding a lookup source

1. Add `hub/dataload/sources/<name>/` with `__init__.py`, `dumper.py` and `uploader.py`.
2. Dumper: a BioThings dumper with a `SCHEDULE`; `LastModifiedHTTPDumper` for files served over HTTP, as `pubtator` and `article_ids` use. With several files, set `ARCHIVE = False` so they stay in one folder when only one changes.
3. Uploader: subclass BioThings' `BaseSourceUploader`, not `NDESourceUploader`; lookup collections skip the pipeline. `name` is the collection name; set `main_source` when one dump loads several collections.
4. Make the field you query `_id`, or index it on the temp collection in `load_data`, as `mdc` does for `dataset_key`.
5. Set `keep_archive = 0` when a reload can come from the dump folder, as `pubtator` and `article_ids` do. A reload holds the live and the temp collection at once.
6. Read the collection with `lookups.find_in(name, field, values, projection)`:
   - When a batch needs it: check `lookups.ready(name, wait=10)` first and raise `RuntimeError("Lookup collection <name> is not loaded; dump and upload the <source> source")`, as `article_ids._find` does.
   - For an optional stage: define `COLLECTION` in its module, as `mdc` does, so the stage is skipped while the collection is empty.
7. Add the collection to [Lookup collections](#lookup-collections).
