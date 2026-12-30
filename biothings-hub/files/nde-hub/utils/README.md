# utils

The upload pipeline that every crawled source runs through, and the lookup data its stages read.

An uploader's `load_data` is wrapped in `nde_upload_wrapper`. Its records go, in batches of 10,000,
through up to 13 stages that add citations, funding and terms and standardize them against ontologies
and curated lookups. `finalize` then scores and validates each record, and BioThings stores it in the
source's collection in the Mongo src database (`nde_hub_src`).

Log lines, failure behaviour and what to redo after a change are in [CLAUDE.md](CLAUDE.md).

1. [Where utils sits](#where-utils-sits)
2. [The pipeline](#the-pipeline)
3. [Finalize](#finalize)
4. [Field ownership](#field-ownership)
5. [Data the stages read](#data-the-stages-read)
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
    pipeline -.->|"EXTRACT_URL"| tagger["EXTRACT tagger<br/>our Docker container"]
```

| Base class ([nde.py](../hub/dataload/nde.py)) | ES mapping | Sources |
|---|---|---|
| `NDESourceUploader` | resource mapping | most sources |
| `NDESourceSampleUploader` | Sample mapping | bacdive, bei, biosample, ceirr, ncbi_geo (GSM), usidnet |
| `NDECombinedUploader` | both, merged | hubmap, node, proteomexchange, vdj |

- All three wrap `load_data` in `nde_upload_wrapper`. biostudies uses BioThings' `ParallelizedSourceUploader` with the same decorator: each input file runs the pipeline on its own, with its own batches and statistics, up to 3 at a time.
- The lookup sources ([pubtator](../hub/dataload/sources/pubtator), [article_ids](../hub/dataload/sources/article_ids), [mdc](../hub/dataload/sources/mdc)) subclass BioThings' `BaseSourceUploader`; their records skip the pipeline.

## The pipeline

[pipeline.py](pipeline.py) `run_pipeline(docs, source, skip, batch_size, post_process)` runs the stages in this order:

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

Dashed: skipped for the whole upload when its lookup file or collection is missing. `post_process` is an optional method of the uploader ([Per-source settings](#per-source-settings)).

For each upload, `run_pipeline`:

1. Picks the active stages. A stage is left out when it is in the uploader's `skip_stages`, or when `Stage.available()` finds its lookup data missing: no lookup file after the [Sheets refresh](#curated-lookup-files), or an empty lookup collection. `available()` also imports the stage's module, `utils/<name>.py`, so text2term (topic_category), rdflib (measurement_technique) and Biopython (citations) load at the first upload that doesn't skip their stage, not when `pipeline.py` is imported.
2. Calls each active stage's `reset()`, which clears what the module cached in the process (its `reset_caches()`).
3. Inserts `post_process` before the first active stage of `mdc`, `lineage` and `corrections`, or at the end when none is active.
4. Drops records whose `_id` is missing, not a string, or blank.
5. For each batch of 10,000 records, runs `validate.clean_description` (joins a list description, strips HTML) and `validate.drop_placeholder_terms` on `species`, `infectiousAgent` and `healthCondition` (removes entries such as "unknown", and `species` or `infectiousAgent` entries such as "environment"), so the stages read cleaned values. Then runs each active stage whose `applies(batch)` is true: a record in the batch needs it. `terms`, `descriptions` and `mdc` get only the records that need them.
6. Runs [`finalize`](#finalize) on each record and yields it.
7. Logs statistics in a `finally` block, so a failed upload logs them too.

Order rules, from the comment above `STAGES`:

- `citations` runs first: it adds funding, species and health conditions that later stages standardize.
- `mdc` runs after `post_process`, so records a source drops are never looked up.
- `corrections` runs after the augmenting stages, once funding is final: it matches on funding identifiers.
- `catalog_identifier` runs last, so it also reaches catalogs a source adds in `post_process`. That holds while one of `mdc`, `lineage` and `corrections` runs: a source that skips all three runs `post_process` after `catalog_identifier`.

### Stages

| # | Stage → entry point | Runs on a batch when a record has | Lookup data | Does |
|---|---|---|---|---|
| 1 | [`citations`](citations.py) → `add_citations` | a `pmids` or `pmcs` key, or a `citation[].doi` | `pubtator_*`, `article_ids_*` ‡ | Resolves PMC ids and DOIs to PMIDs; adds each paper's PubMed citation and grants, and the species (none on a BacDive record) and diseases that PubTator, NCBI's text mining of PubMed, annotated on the paper and the record's text mentions; removes `pmids` and `pmcs` |
| 2 | [`funding`](funding.py) → `standardize_funding` | `funding` | — | Replaces a grant whose identifier is an NIH project or contract number with NIH RePORTER's grant; names the funders of grants without an identifier through Crossref; replaces a funder's Crossref Funder ID with its ROR id; drops repeated grants |
| 3 | [`terms`](terms.py) → `standardize_terms` | `species`, `infectiousAgent` or `healthCondition` ¹ | — | Leaves values flagged `curatedBy`, `fromPMID` or `fromEXTRACT` as they are. Replaces the others with the standard term [cache.db](#cachedb) stores under their name, unless the value gives a different identifier; resolves the species still left by the NCBI taxon id the record gives, or else by the one taxon NCBI Taxonomy lists under the name, with UniProt's details of the taxon; drops repeated terms and the place names in `terms.DROP_LIST_TERMS`; files each taxon under `species` (hosts) or `infectiousAgent` by its UniProt lineage |
| 4 | [`descriptions`](descriptions.py) → `augment_from_descriptions` | a `description` or `text`, and no taxa (`species`, `infectiousAgent`) or no `healthCondition` ² | — | Sends the description, and a record's unindexed `text`, to the [EXTRACT tagger](#extract-tagger): for species when the record has no taxa, for diseases when it has no `healthCondition`. Keeps the mentions that match a UniProt taxon or an ontology term |
| 5 | [`measurement_technique`](measurement_technique.py) → `process_measurement_technique` | `measurementTechnique` | `<source>.csv` † | Replaces repository technique names with curated terms, adding a term once when several names map to it; `DELETE` drops a name; `NONE` leaves a name as the repository gives it; a `Field` column routes a name to `keywords` or another field |
| 6 | [`nctid`](nctid.py) → `add_nct_measurement_techniques` | `nctid` | `nctid.csv` † | Adds the NCIT techniques curated for the trial's ClinicalTrials.gov study design |
| 7 | [`additional_type`](additional_type.py) → `curate_additional_types` | an `isBasedOn` or `hasPart` entry with `additionalType` | `<source>.tsv` † | Replaces `additionalType` labels with curated terms; `DELETE` removes the label |
| 8 | [`topic_category`](topic_category.py) → `add_topic_category` | — (every batch) | `<source>.json` † | Adds GPT-assigned topics mapped to EDAM |
| 9 | [`disambiguating_description`](disambiguating_description.py) → `add_disambiguating_description` | — (every batch) | `<source>.csv` † | Sets the curated summary for the record's `_id` |
| – | `post_process` (uploader method) | — (every batch) | — | Source-specific; returns the record, or `None` to drop it |
| 10 | [`mdc`](mdc.py) → `add_data_citations` | `@type` `Dataset` | `mdc` †, `article_ids_doi` ‡ | Looks up the record's `_id`, `identifier`, `doi`, SRA accession URL and the Zenodo versions in `sameAs`; adds Make Data Count links: Primary papers to `citation`, Secondary to `citedBy`, and a reuse `interactionStatistic` |
| 11 | [`lineage`](lineage.py) → `process_lineage` | — (every batch) | — | On the record types of ² and bio.tools ComputationalTools, sets `_meta.lineage` for the taxonomy browser: a `{taxon, parent_taxon}` pair for each numeric taxon of the record and its ancestors |
| 12 | [`corrections`](corrections.py) → `apply_corrections` | — (every batch) | — | Adds curated `sourceOrganization` entries, matched by `_id` or funding identifier |
| 13 | [`catalog_identifier`](catalog_identifier.py) → `add_catalog_identifiers` | `includedInDataCatalog` | `catalog_identifier_lookup.tsv` † | Sets each catalog's `identifier` from its `name` |

† Missing: the stage is skipped for the whole upload. ‡ Not loaded: a batch that needs it fails the upload.<br>
¹ Not for a Sample without `additionalType: BioSample` (`common.supports_term_standardization`).<br>
² Only Dataset, DataCollection, ResourceCatalog, or a BioSample Sample (`common.supports_description_enrichment`).<br>
`<source>` is the uploader's `main_source`, or its `name`: ncbi_geo's GSE and GSM uploaders share one set of files.

## Finalize

`pipeline.finalize(doc)`, on every record, in order:

1. `validate.add_date`: sets `date` to the latest of `date`, `dateCreated`, `dateModified`, `datePublished` and `distribution[].dateModified`, ignoring future dates; removes `date` when there are none. Fills a missing `dateModified` from `distribution`.
2. `validate.drop_placeholder_terms`: removes entries named like `unknown`, `n/a` or `not specified` (`validate.PLACEHOLDER_TERMS`) from `species`, `infectiousAgent`, `healthCondition`, `measurementTechnique` and `spatialCoverage`, and `species` and `infectiousAgent` entries for a taxon that names no organism, such as root or unidentified (`taxonomy.PLACEHOLDER_TAXA`), or named for the environment a sample came from, such as "ENV" or "environmental samples" (`validate.NOT_ORGANISMS`); removes a field left empty. It ran on the first three fields before the stages; here it also catches what the stages added.
3. `validate.add_metadata_score`: writes `_meta.completeness` and the `_meta.*_fields` lists, from the required and recommended fields in [scores.py](../scores.py) for the record's `@type`.
4. `validate.check_schema`: collects every issue, then raises one `AssertionError`. Checks `_id`, `@type` and `url`; `includedInDataCatalog`, each item with `archivedAt`; the `@type` of nested objects (`author`, `funding`, `citation`, `species`, …), accepting subtypes; `conditionsOfAccess` and a Sample's `creativeWorkStatus` against their allowed values; `version` only as text, on a Dataset, ResourceCatalog or DataCollection.
5. Casefolds `_id`.
6. Drops the record, with a warning, when its BSON is 16 MiB or more.

[schema_types.py](schema_types.py) resolves subtypes: it asks `discovery.biothings.io/api/registry/<registry>/<curie>` for a class's `parent_classes` and caches the answer for the process. An exact type match needs no request.

## Field ownership

In pipeline order. The term fields are `species`, `infectiousAgent` and `healthCondition`.

| Field | Changed by, in order | Change |
|---|---|---|
| `description` | `clean_description`, before the stages | lists joined, HTML stripped; `<br>` and closing block tags become line breaks |
| term fields | `drop_placeholder_terms`, before the stages | placeholder entries such as "unknown" removed |
| `pmids`, `pmcs` | citations | read, then removed from every record in the batch |
| `citation` | citations, mdc | citations appends the PubMed citation, merging the record's own entry for the same paper into it; mdc appends Primary papers when the record has no citation |
| `citedBy` | mdc | Secondary papers appended |
| `interactionStatistic` | mdc | one reuse counter appended when the record has Secondary links |
| `funding` | citations, funding | citations appends PubMed grants and names their funders; funding replaces NIH grants with RePORTER's grant, names other funders through Crossref and ROR and drops repeated grants |
| `species`, `infectiousAgent` | citations, terms, descriptions | citations adds PubTator taxa the record doesn't already list by name; terms standardizes values and files them by classification; descriptions adds EXTRACT taxa |
| `healthCondition` | citations, terms, descriptions | citations adds PubTator diseases the record doesn't already list by name; terms replaces values found in `health_condition_terms` that give no other identifier; descriptions adds EXTRACT diseases and standardizes the source's uncurated ones |
| `measurementTechnique` | measurement_technique, nctid | names replaced by curated terms; NCIT terms appended |
| `keywords`, other fields named in `Field` (e.g. `variableMeasured`) | measurement_technique | a row's `Field` routes the value there: `keywords` gets the name, any other field the term; only `keywords` is tracked in the statistics |
| `isBasedOn`, `hasPart` | additional_type | each entry's `additionalType` replaced or removed |
| `topicCategory` | topic_category | EDAM terms appended |
| `disambiguatingDescription` | disambiguating_description | overwritten |
| `_meta.lineage` | lineage | set; removed from ineligible records and from records with no numeric taxon id |
| `sourceOrganization` | corrections | entries appended, with `correctionApproved` |
| `includedInDataCatalog` | catalog_identifier | `identifier` overwritten |
| `date`, `dateModified` | finalize: `add_date` | `date` set to the latest date; a missing `dateModified` filled |
| term fields, `measurementTechnique`, `spatialCoverage` | finalize: `drop_placeholder_terms` | placeholder entries removed |
| `_meta.completeness`, `_meta.*_fields` | finalize: `add_metadata_score` | set |
| `_id` | finalize | casefolded |

`post_process` can change any field.

| Property on an added value | Set by |
|---|---|
| `fromPMID: true` | citations: the citations (unless merged with the record's own entry), grants and PubTator terms it adds |
| `fromEXTRACT: true` | descriptions: terms the EXTRACT tagger found in the description or `text` |
| `fromNCT: true` | nctid |
| `fromGPT: true` | topic_category |
| `fromMDC: true` | mdc: papers and the counter |
| `isCurated` | `true`: measurement_technique and additional_type terms, and diseases matched in the BioThings ontology APIs (terms, descriptions). `false`: what citations adds, and nctid's terms. Taxa from terms and descriptions: either, by how they were resolved |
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
        tagger["EXTRACT tagger<br/>our Docker container"]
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
    tagger -->|"answers, stored by descriptions"| cachedb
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

[cache.py](cache.py): every API answer the stages keep between uploads, in `/data/nde-hub/standardizers/cache.db` (SQLite).

- One table per `Cache("<table>")`, with rows `(key PRIMARY KEY, value, updated)`. `value` is JSON, or NULL for a miss: the question was asked and got no answer. `updated` is the write time in epoch seconds.
- `put_many` stores answers; an answer replaces a miss. `miss_many` records misses; a miss replaces only an expired answer.
- Expiry is set per table: `Cache("<table>", max_age=…, miss_age=…)`, in seconds; `None` never expires. `get_many` and `misses` read only rows within that age, so an older row is asked again. `get_many(keys, any_age=True)` and `items()` read answers of any age.
- `normalize=True` (the default) lower-cases and strips keys on write and read.
- Reads go to the file every time, so a row one worker writes is seen by the next read. Exception: `terms` loads `pubtator_species_terms` and `health_condition_terms` with `items()` once per upload, so it misses rows written later in that upload.
- One connection per process and thread, WAL journal, 60 s busy timeout. Keep the file on local disk: WAL does not work over a network filesystem.

Unless the last column says otherwise, answers are read for 365 days and misses for 90, and a failed request stores nothing.

| Table | Key | Value | Written and read by | A miss means; other expiry |
|---|---|---|---|---|
| `pubmed_efetch` | PMID | `{citation, funding}` from EFetch | citations | no misses. Answers 90 days |
| `mesh_names` | MeSH id | names, preferred first | citations | ESearch reports the id not found |
| `pubtator_species_terms` | mention ᴺ | species term | citations; terms reads it | no misses |
| `health_condition_terms` | mention ᴺ or ontology id | condition term | citations, descriptions; terms reads it | no misses |
| `species_details` | species name ᴺ | UniProt term with lineage and classification | descriptions; terms reads it, as the taxon a name was resolved to before | no misses |
| `taxon_details` | taxon id | UniProt details; for a taxon merged into another, that taxon's | `terms.taxon_details` (terms, descriptions, citations, dde) | UniProt doesn't have the id, the taxon is deleted, or it was merged into a taxon UniProt doesn't have |
| `taxon_names` | species name ᴺ, single spaces | the id of the taxon the name stands for, and the part of the name that is the taxon's name | terms | the name stands for no taxon, or for several |
| `extract_species`, `extract_disease` | record `_id` and a digest of the text the tagger reads | the [EXTRACT tagger](#extract-tagger)'s TSV response | descriptions | a failed request, asked again after 1 hour. Answers never expire: edited text gets a new key |
| `description_species_rejects` | mention + candidate taxon ids | misses only | descriptions | no candidate taxon matches the mention |
| `health_condition_rejects` | mention ᴺ or ontology id | misses only | descriptions | the ontology APIs have no term for it |
| `pubtator_rejects` | MeSH or taxon id + mention ᴺ | misses only | citations | the PubTator term doesn't match the mention |
| `nih_grants` | grant id, spaces removed, lower-cased | `MonetaryGrant` | funding | RePORTER has no project for the NIH project or contract number |
| `crossref_funders` | funder name | `Organization`, with the ROR id when ROR lists the Crossref Funder ID; the name alone when Crossref has no match | `funding.standardize_funder` (funding, citations) | no misses |
| `ror_funder_ids` | Crossref Funder ID | ROR id and parent name of the organization listing it | `funding._ror` (funding, citations) | ROR lists no organization |
| `taxon_lineage` | taxid | ancestor taxids | lineage | no misses |
| `taxon_parent` | taxid | parent taxid, or null | lineage | no misses |
| `trial_designs` | NCT id | `designModule` | nctid | no misses. Answers 30 days |
| `ols_labels` | term IRI | OLS label | `common.ols_label` (nctid, measurement_technique) | no misses |
| `corrections_index` | `index` | the corrections index: record ids and funding patterns with their organizations | corrections | no misses. Answers 1 day |
| `pubmed_summaries` | PMID ᴺ | ESummary description | mdc | no misses |
| `crossref_works` | DOI ᴺ | Crossref description | mdc | Crossref has no work |

ᴺ normalized key.

### Lookup collections

Hub sources load these into the Mongo src database. Stages read them through [lookups.py](lookups.py).

| Collection | Source, schedule | Upstream | Document | Read by |
|---|---|---|---|---|
| `pubtator_species`, `pubtator_disease` | `pubtator`, Mondays 06:00 | NCBI PubTator3 `species2pubtator3.gz`, `disease2pubtator3.gz` | `_id`: PMID (int); `annotations`: `[{id, mentions}]` | citations |
| `article_ids_doi` | `article_ids`, Tuesdays 06:00 | Europe PMC `PMID_PMCID_DOI.csv.gz` | `_id`: DOI, normalized; `pmid`, `pmcid` | citations, mdc |
| `article_ids_pmcid` | `article_ids`, Tuesdays 06:00 | NCBI `PMC-ids.csv.gz` | `_id`: PMCID; `pmid` | citations |
| `mdc` | `mdc`, 3rd of the month 12:00 | Make Data Count release table in BigQuery | `_id`: `dataset_key\|publication_doi\|citation_type`; link fields; index on `dataset_key` | mdc |

- A successful dump queues its source's upload. The upload replaces the collection with two renames; between them it does not exist.
- The `mdc` dumper is disabled unless `MDC_GOOGLE_CREDENTIALS` is set. It dumps the newest release at or after `mdc.MIN_RELEASE`, when that is newer than the last uploaded release.
- `lookups.ready(name, wait=0)`: true when the collection holds a document. With `wait`, checks every second for up to `wait` seconds; citations and `article_ids` wait 10 s.
- `lookups.find_in(name, field, values, projection=None)`: queries 5,000 values at a time, and reads a chunk again when the collection was replaced or the connection dropped during the query.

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

[drive_lookups.py](drive_lookups.py) refreshes the three sheet-backed files at the start of every upload, from `Stage.available()`:

- Off unless `GOOGLE_SERVICE_ACCOUNT_FILE` and `LOOKUP_SPREADSHEETS` are set. The service account needs Viewer access to the sheets.
- Reads the tabs through the Sheets API and converts them to the file's columns. Replaces the file atomically, and only when its text changed.
- Keeps the local file when the sheet can't be read, lacks a required column, or gives an empty table for a file that has rows. It never raises.

### EXTRACT tagger

The descriptions stage finds species and diseases in a record's text with JensenLab's tagger, the engine and dictionary behind EXTRACT (tagger.jensenlab.org). The hub runs its own copy: the `nde-extract-tagger` Docker container, on the hub host or another machine, built from [extract-tagger](../../../../extract-tagger/README.md). The dictionary is in the image, so tagging calls no outside service. The extract-tagger README covers building and running the container, and its extra stop list.

- The stage sends one `POST` to `EXTRACT_URL` (default `http://localhost:8020/GetEntities`) for each record whose text has no stored answer: `document` is the text, `entity_types` is `-2` (species), `-26` (diseases) or both, and `format` is `tsv`.
- Answers are kept in `extract_species` and `extract_disease`, keyed by the record's `_id` and a digest of its text, and never expire. A record is sent again only when its text changes.
- A record whose request fails is skipped, and asked again after an hour.
- Two lists remove wrong names. The tagger's `extra_stop.tsv` stops names that EXTRACT itself leaves untagged. The stage's `BASIC_DROP_LIST` and `ADVANCED_DROP_RULES` drop names that both get wrong for NDE's records, such as place names.

### External services

The [EXTRACT tagger](#extract-tagger) is our own container and isn't listed here.

| Service | Endpoint | Used by | Answers kept in | Setting |
|---|---|---|---|---|
| NCBI E-utilities EFetch, through Biopython | `eutils.ncbi.nlm.nih.gov` | citations | `pubmed_efetch` | `GEO_EMAIL`, `GEO_API_KEY` |
| NCBI E-utilities ESearch + ESummary, `db=mesh`, through Biopython | `eutils.ncbi.nlm.nih.gov` | citations (MeSH names) | `mesh_names` | `GEO_EMAIL`, `GEO_API_KEY` |
| NCBI E-utilities ESummary, `db=pubmed` | `eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi` | mdc | `pubmed_summaries` | `GEO_EMAIL`, `GEO_API_KEY` |
| Crossref works | `api.crossref.org/works` | mdc | `crossref_works` | `GEO_EMAIL` as `mailto` |
| Crossref funders | `api.crossref.org/funders` | funding, citations | `crossref_funders` | `NDE_CONTACT_EMAIL` as `mailto` and in the User-Agent |
| ROR | `api.ror.org/v2/organizations` | funding, citations | `crossref_funders`, `ror_funder_ids` | — |
| NIH RePORTER | `api.reporter.nih.gov/v2/projects/search` | funding | `nih_grants` | — |
| UniProt taxonomy | `rest.uniprot.org/taxonomy/taxonIds/<ids>`, 500 taxa a request, through `terms.taxon_details` | terms, descriptions, citations, dde | `taxon_details` | `NDE_CONTACT_EMAIL` in the User-Agent |
| BioThings ontology APIs (MONDO, HPO, DOID, NCIT), through `terms.query_condition` | `biothings.transltr.io` | citations, descriptions, dde | `health_condition_terms`, `health_condition_rejects`, `pubtator_rejects`; dde: in-process only | `NDE_CONTACT_EMAIL` in the User-Agent |
| MyTaxon, through `biothings_client` | taxon client | lineage | `taxon_lineage`, `taxon_parent` | — |
| MyTaxon query | `t.biothings.io/v1/query` | terms (the taxon NCBI Taxonomy lists under a species name) | `taxon_names` | `NDE_CONTACT_EMAIL` in the User-Agent |
| ClinicalTrials.gov API v2 | `clinicaltrials.gov/api/v2/studies` | nctid; `clinical_trials` (vivli) | `trial_designs` (nctid only) | — |
| EBI OLS4 | `www.ebi.ac.uk/ols4/api/terms` | nctid (NCIT names), measurement_technique (term labels), through `common.ols_label` | `ols_labels` | — |
| Term URLs, through rdflib | each row's `URL` | measurement_technique | in-process | — |
| text2term ontology cache | EDAM OWL | topic_category | `topic_categories/cache` | — |
| DDE schema registry | `discovery.biothings.io/api/registry` | `check_schema`, through `schema_types` | in-process | — |
| DDE property sheet (Google Sheets CSV export) | `docs.google.com` | dde | in-process | — |
| GitHub API | `api.github.com` | corrections | `corrections_index` | `token` |
| Google Sheets API | `sheets.googleapis.com` | drive_lookups | the lookup files | `GOOGLE_SERVICE_ACCOUNT_FILE`, `LOOKUP_SPREADSHEETS` |
| Google BigQuery | project `ds-make-data-count` | `mdc` dumper | dump files | `MDC_GOOGLE_CREDENTIALS` |

## Per-source settings

| Setting on the uploader | Effect | Used by |
|---|---|---|
| `skip_stages = ("descriptions",)` | the listed stages don't run; an unknown name raises `ValueError` | gxa |
| `post_process(self, doc)` | runs after stage 9, before the first active of `mdc`, `lineage`, `corrections`; return the record, or `None` to drop it | bei, biosample, clinepidb, covid_radx, dbgap, pdb |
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
| `GEO_EMAIL`, `GEO_API_KEY` | citations, mdc: NCBI E-utilities email and key; Crossref `mailto` | none: set them in `config_local.py`. citations and mdc import them, so without them every upload fails unless it skips both stages |
| `token` | corrections: GitHub API token | none: set it in `config_local.py`. corrections imports it, so without it every upload fails unless it skips corrections |
| `GOOGLE_SERVICE_ACCOUNT_FILE` | drive_lookups: service-account key file | `None`: Sheets sync off |
| `LOOKUP_SPREADSHEETS` | drive_lookups: spreadsheet id per stage, keys `measurement_technique`, `nctid`, `disambiguating_description` | `{}`: Sheets sync off |
| `MDC_GOOGLE_CREDENTIALS` | `mdc` dumper: service-account key file for BigQuery | `None`: dumper disabled |
| `DATA_ARCHIVE_ROOT` | every source's dump folders, lookup sources included | `/data/nde-hub/datasources` |
| `NDE_CONTACT_EMAIL` | `common.USER_AGENT`, sent to Crossref funders, UniProt, MyTaxon (terms) and the BioThings ontology APIs, and funding's Crossref `mailto` (polite pool): a project address API operators can write to | `None`: the User-Agent names the project and its URL only, and no `mailto` is sent |
| `EXTRACT_URL` | descriptions: the `GetEntities` endpoint of the [EXTRACT tagger](#extract-tagger) container. Set it in `config_local.py` when the tagger runs on another machine, or when the hub runs in a container ([extract-tagger](../../../../extract-tagger/README.md)). Not tagger.jensenlab.org: it refuses the hub's volume and long texts | `http://localhost:8020/GetEntities` |

Paths set in the modules: `cache.DB_PATH`, `measurement_technique.LOOKUP_DIR`, `nctid.CSV_FILE`, `disambiguating_description.LOOKUP_DIR`, `topic_category.LOOKUP_DIR` and `CACHE_DIR`, `additional_type.LOOKUP_DIR`, `catalog_identifier.LOOKUP_FILE`. They are fixed: they don't follow `DATA_FOLDER`. `nctid.CSV_FILE` is under `/nvme`, not `/data`.

## Module map

| Role | Modules |
|---|---|
| Pipeline | [`__init__`](__init__.py) (exports `nde_upload_wrapper`, `run_pipeline`, `finalize`, `STAGE_NAMES`, `iter_ndjson`, `retry`, `as_list`), [`pipeline`](pipeline.py), [`common`](common.py) |
| Stages | `citations`, `funding`, `terms`, `descriptions`, `measurement_technique`, `nctid`, `additional_type`, `topic_category`, `disambiguating_description`, `mdc`, `lineage`, `corrections`, `catalog_identifier` |
| Stage helpers | [`term_matching`](term_matching.py): matching of mentions and term names, for citations, descriptions and terms. [`taxonomy`](taxonomy.py): host or infectious agent, from a UniProt lineage, and `PLACEHOLDER_TAXA`, the taxa that name no organism, shared by terms and `validate.drop_placeholder_terms` |
| Data access | [`cache`](cache.py): cache.db. [`lookups`](lookups.py): Mongo lookup collections. [`article_ids`](article_ids.py): DOI and PMCID to PMID. [`drive_lookups`](drive_lookups.py): Sheets sync |
| Finalize | [`validate`](validate.py), [`schema_types`](schema_types.py), [`../scores.py`](../scores.py) |
| Called by uploaders | [`dde`](dde.py), [`clinical_trials`](clinical_trials.py), [`sex`](sex.py) |
| Called by the build | [`combine`](combine.py): `identifier_deduplication`'s `combine_fields` keeps both records' `author` and `funding` entries when two records merge |
| Data files | [`additional_type_lookup/`](additional_type_lookup), [`catalog_identifier_lookup.tsv`](catalog_identifier_lookup.tsv) |

Imports between modules. Dotted: imported inside a function. Most modules also import `common`; those edges are left out.

```mermaid
flowchart LR
    init["__init__"] --> pipeline
    pipeline --> validate
    validate --> schema_types
    validate --> scores["../scores.py"]
    validate --> taxonomy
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
    terms --> taxonomy
    terms --> term_matching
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
    dde --> terms
```

## Adding a stage

1. Write `utils/<name>.py` with an entry point that takes `(docs, source)`, the batch and the source name, and returns or yields the records. The module may also define:
   - `lookup_file(source)`: the path of its curated file. The stage is skipped for the upload when the file is missing. For a file curated in a Google Sheet, add the stage to `drive_lookups._spec`, its required columns to `drive_lookups.REQUIRED_COLUMNS`, and its sheet to `LOOKUP_SPREADSHEETS`.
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
6. Add the stage to this README, its failure behaviour to [CLAUDE.md](CLAUDE.md), and the stage to the table in the [new-source skill](../../../../.claude/skills/new-source/SKILL.md).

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
