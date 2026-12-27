import csv
import datetime
import email.utils
import json
import logging
import os
import re
import sqlite3
import threading
import time
import xml.etree.ElementTree as ET
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from itertools import islice
from time import sleep
from urllib.error import ContentTooShortError

import pandas as pd
import requests
from sql_database import NDEDatabase

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger("nde-logger")

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

INVALID_SAMPLE_VALUES = {
    "-", "?", "blank", "ignore", "missing", "na", "n/a", "nan", "none",
    "null", "not applicable", "not collected", "not determined",
    "not provided", "not recorded", "restricted access",
    "unspecified", "unk", "unknown",
}

# Maps SRA sample attribute tags to aggregateElement field names
AGGREGATE_ATTR_MAP = {
    "sex": "sex",
    "Sex": "sex",
    "cell_type": "cellType",
    "cell type": "cellType",
    "cell_line": "cellType",
    "cell line": "cellType",
    "Cell line": "cellType",
    "cell line name": "cellType",
    "dev_stage": "developmentalStage",
    "development_stage": "developmentalStage",
    "developmental_stage": "developmentalStage",
    "developmental stage": "developmentalStage",
    "genotype": "associatedGenotype",
    "strain": "associatedGenotype",
    "phenotype": "associatedPhenotype",
    "tissue": "anatomicalStructure",
    "tissue_type": "anatomicalStructure",
    "organism part": "anatomicalStructure",
    "body site": "anatomicalStructure",
    "body_site": "anatomicalStructure",
    "source_name": "sampleType",
    "sample_type": "sampleType",
}

# Maps SRA sample attribute tags to dataset-level field names
DATASET_ATTR_MAP = {
    "disease": "healthCondition",
    "host_disease": "healthCondition",
    "disease_state": "healthCondition",
}

# Sample attribute tags naming the organism a sample was taken from
HOST_TAGS = ("host", "host_scientific_name")
# A library's source (GENOMIC, TRANSCRIPTOMIC, ...) and selection (RANDOM, PCR, cDNA, ...), enumerated
# values that the hub's measurementTechnique lookup maps to ontology terms alongside its strategy.
LIBRARY_TECHNIQUE_FIELDS = ("library_source", "library_selection")
# isolation_source is free text ("Stock", "Patient isolate"), so it is a keyword; a study
# keeps at most this many. BioSample records carry each sample's own.
MAX_ISOLATION_SOURCES = 50

# The SRA_Accessions.tab columns cached for each study, in the order query_sra reads them
STUDY_COLUMNS = [
    "Accession",
    "Type",
    "Status",
    "Updated",
    "Published",
    "Experiment",
    "Sample",
    "BioProject",
    "ReplacedBy",
]
# The list's Updated value that a cache entry was fetched with: the entry ends with its list row
FTP_UPDATED = re.compile(r'"ftp_updated": "([^"]*)"')
# A request that NCBI refuses or fails is asked this many times in all
REQUEST_TRIES = 3
# Without an API key NCBI allows three requests a second: three threads, each waiting 1.1 s before
# a request. With a key it allows ten, and the threads share a clock that lets this many requests
# start a second. The GEO dumper uses the same key for a few searches.
THREADS = 3
KEYED_THREADS = 6
KEYED_REQUESTS_PER_SECOND = 6
# An update that could not ask NCBI for this share of its studies (and more than a handful) is not saved
MAX_FAILED_SHARE = 0.05
MIN_FAILED = 100
RUN_SELECTOR_URL = "https://www.ncbi.nlm.nih.gov/Traces/study/?acc={}"
DBGAP_STUDY_URL = "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id={}"
# Like isBasedOn, distribution lists at most this many runs
MAX_RUN_FILES = 100
# parse() builds a record from the last rows of a study's cache entry, at most this many, the
# entry's list row among them. So no more of a study's runs than these are fetched.
MAX_ENTRY_ROWS = 18_000
MONTHS = {
    month: i
    for i, month in enumerate(("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec"), 1)
}


def clean_attribute(value):
    """A sample attribute value, stripped, or None when it is a placeholder such as "missing"."""
    value = str(value or "").strip()
    if not value or value.casefold() in INVALID_SAMPLE_VALUES or value.casefold().startswith("missing:"):
        return None
    return value


def collection_dates(value):
    """The dates in an INSDC collection_date as ISO strings (YYYY, YYYY-MM or YYYY-MM-DD).

    Takes "2018-05", "2020-02-14T10:00Z", "13-Jun-2020", "Jun-2020" and ranges of
    these ("2016-01-30/2018-12-01"). Returns [] for anything else, or a date in the future.
    """
    dates = []
    for part in str(value).split("/"):
        part = part.strip()
        if match := re.fullmatch(r"(\d{4})(?:-(\d{2}))?(?:-(\d{2}))?(?:T[\d:.]+Z?)?", part):
            year, month, day = match.groups()
        elif match := re.fullmatch(r"(?:(\d{1,2})-)?([A-Za-z]{3})-(\d{4})", part):
            day, month, year = match.groups()
            if not (month := MONTHS.get(month.casefold())):
                return []
        else:
            return []
        try:
            datetime.date(int(year), int(month or 1), int(day or 1))
        except ValueError:
            return []
        date = "-".join(f"{int(n):02d}" if i else n for i, n in enumerate((year, month, day)) if n)
        if int(year) < 1800 or date > datetime.date.today().isoformat()[: len(date)]:
            return []
        dates.append(date)
    return dates


def file_size(size):
    """A byte count as text, as in "559.99 MB"."""
    try:
        size = float(size)
    except (TypeError, ValueError):
        return None
    for unit in ("bytes", "KB", "MB", "GB"):
        if size < 1000:
            break
        size /= 1000
    else:
        unit = "TB"
    return f"{int(size)} bytes" if unit == "bytes" else f"{size:.2f} {unit}"


class FetchFailed(Exception):
    """NCBI could not be asked for a study: a refused or failed request, or an unreadable answer."""


def _http_day(value):
    """The day of an HTTP date ("Thu, 24 Dec 2026 10:16:46 GMT") as YYYY-MM-DD, or None."""
    try:
        return email.utils.parsedate_to_datetime(value).date().isoformat()
    except (TypeError, ValueError):
        return None


class NCBI_SRA(NDEDatabase):
    # override variables
    SQL_DB = "ncbi_sra.db"
    EXPIRE = datetime.timedelta(days=365)

    # Used for testing small chunks of data
    DATA_LIMIT = None

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # accession -> (Visibility, Received) from this run's SRA_Accessions.tab, for every live study
        self.study_access = {}
        # The day NCBI wrote this run's SRA_Accessions.tab
        self.list_day = None
        # The studies that this run could not ask NCBI for
        self.failed = 0
        # When the next request may start, for the threads of a crawl that has an API key
        self._pace_lock = threading.Lock()
        self._next_request = 0.0
        self.ncbi_api_key = os.environ.get("NCBI_API_KEY")
        if not self.ncbi_api_key:
            try:
                from config_local import GEO_API_KEY
                self.ncbi_api_key = GEO_API_KEY
            except ImportError:
                pass

    def _eutils_params(self, params):
        """Add standard eutils parameters including API key if available."""
        params["tool"] = "nde-crawlers"
        params["email"] = "nde@scripps.edu"
        if self.ncbi_api_key:
            params["api_key"] = self.ncbi_api_key
        return params

    def _request_delay(self):
        """Sleep to respect NCBI rate limits. 3 req/s without key, 10 req/s with key."""
        if not self.ncbi_api_key:
            sleep(1.1)
            return
        with self._pace_lock:
            now = time.monotonic()
            start = max(now, self._next_request)
            self._next_request = start + 1 / KEYED_REQUESTS_PER_SECOND
        sleep(start - now)

    def _download_file(self, url, dest, max_retries=10):
        """Download a file with progress logging and retry logic."""
        retry_count = 0
        while True:
            try:
                logger.info(f"Starting download: {url}")
                with requests.get(url, stream=True, timeout=300) as r:
                    r.raise_for_status()
                    self.list_day = _http_day(r.headers.get("last-modified"))
                    total = int(r.headers.get("content-length", 0))
                    if total:
                        logger.info(f"File size: {total / (1024**3):.2f} GB")
                    else:
                        logger.info("File size: unknown")
                    downloaded = 0
                    last_log = 0
                    log_interval = 500 * 1024 * 1024  # 500 MB
                    dl_start = time.time()
                    with open(dest, "wb") as f:
                        for chunk in r.iter_content(chunk_size=8 * 1024 * 1024):
                            f.write(chunk)
                            downloaded += len(chunk)
                            if downloaded - last_log >= log_interval:
                                elapsed = time.time() - dl_start
                                speed = downloaded / elapsed / (1024**2) if elapsed > 0 else 0
                                if total:
                                    pct = downloaded / total * 100
                                    logger.info(
                                        f"Download progress: {downloaded / (1024**3):.2f} / "
                                        f"{total / (1024**3):.2f} GB ({pct:.1f}%) - {speed:.1f} MB/s"
                                    )
                                else:
                                    logger.info(
                                        f"Download progress: {downloaded / (1024**3):.2f} GB - {speed:.1f} MB/s"
                                    )
                                last_log = downloaded
                elapsed = time.time() - dl_start
                logger.info(f"Download complete: {downloaded / (1024**3):.2f} GB in {elapsed:.0f}s")
                return
            except (ContentTooShortError, requests.exceptions.RequestException) as e:
                retry_count += 1
                if retry_count > max_retries:
                    raise
                logger.error(f"Download error: {e}. Retry {retry_count}/{max_retries}")
                sleep(retry_count * 2)

    @staticmethod
    def _xml_text(element, path, attr=None):
        """Safely extract text or attribute from an XML element."""
        try:
            el = element.find(path)
            if el is None:
                return ""
            if attr:
                return el.attrib.get(attr, "")
            return el.text or ""
        except (AttributeError, KeyError):
            return ""

    def _parse_efetch_xml(self, xml_text):
        """Parse efetch XML into list of run-level metadata dicts."""
        root = ET.fromstring(xml_text)
        results = []

        for pkg in root.findall("EXPERIMENT_PACKAGE"):
            d = {}
            d["experiment_accession"] = self._xml_text(pkg, "./EXPERIMENT", "accession")
            d["experiment_title"] = self._xml_text(pkg, "./EXPERIMENT/TITLE")

            lib = pkg.find("./EXPERIMENT/DESIGN/LIBRARY_DESCRIPTOR")
            if lib is not None:
                d["library_strategy"] = self._xml_text(lib, "LIBRARY_STRATEGY")
                d["library_source"] = self._xml_text(lib, "LIBRARY_SOURCE")
                d["library_selection"] = self._xml_text(lib, "LIBRARY_SELECTION")

            platform_el = pkg.find("./EXPERIMENT/PLATFORM")
            if platform_el is not None and len(platform_el) > 0:
                if len(platform_el[0]) > 0:
                    model_text = platform_el[0][0].text
                    if model_text:
                        d["model"] = model_text.strip()

            d["organisation"] = self._xml_text(pkg, "./Organization/Name")

            d["sample_accession"] = self._xml_text(pkg, "./SAMPLE", "accession")
            d["sample_title"] = self._xml_text(pkg, "./SAMPLE/TITLE")
            d["taxon_name"] = self._xml_text(
                pkg, "./SAMPLE/SAMPLE_NAME/SCIENTIFIC_NAME"
            )

            # Extract BioSample accession (SAMN ID) - resolvable unlike SRS IDs
            for ext_id in pkg.findall("./SAMPLE/IDENTIFIERS/EXTERNAL_ID"):
                if ext_id.attrib.get("namespace") == "BioSample" and ext_id.text:
                    d["biosample_accession"] = ext_id.text.strip()
                    break

            # Sample attributes (captures cell line, strain, HapMap fields, etc.)
            sample_attrs = pkg.find("./SAMPLE/SAMPLE_ATTRIBUTES")
            if sample_attrs is not None:
                for attr_el in sample_attrs:
                    tag = attr_el.findtext("TAG")
                    value = attr_el.findtext("VALUE")
                    if tag and value:
                        d[tag] = value

            d["study_title"] = self._xml_text(pkg, "./STUDY/DESCRIPTOR/STUDY_TITLE")
            d["experiment_desc"] = self._xml_text(
                pkg, "./EXPERIMENT/DESIGN/DESIGN_DESCRIPTION"
            )
            d["study_abstract"] = self._xml_text(
                pkg, "./STUDY/DESCRIPTOR/STUDY_ABSTRACT"
            )

            # The study's PubMed links
            pmids = [
                xref.findtext("ID", "").strip()
                for xref in pkg.findall("./STUDY/STUDY_LINKS/STUDY_LINK/XREF_LINK")
                if xref.findtext("DB", "").strip().casefold() == "pubmed"
            ]
            if pmids := [pmid for pmid in pmids if pmid.isdigit()]:
                d["study_pubmed_ids"] = pmids

            for run_el in pkg.findall("./RUN_SET/RUN"):
                d2 = dict(d)
                d2["run"] = run_el.attrib.get("accession", "")
                d2["published"] = run_el.attrib.get("published", "")
                # The run's normalized SRA file, free to download; dbGaP runs list none
                for sra_file in run_el.findall("./SRAFiles/SRAFile"):
                    url = sra_file.attrib.get("url", "")
                    if sra_file.attrib.get("semantic_name") == "SRA Normalized" and url.startswith("https://"):
                        d2["sra_file_url"] = url
                        d2["sra_file_size"] = sra_file.attrib.get("size", "")
                        d2["sra_file_date"] = sra_file.attrib.get("date", "")
                        break
                results.append(d2)

        return results

    def _ask(self, url, params, timeout, read):
        """read(response) for a request to NCBI eutils.

        A request that NCBI refuses or fails, or whose answer cannot be read, is repeated,
        REQUEST_TRIES times in all; then FetchFailed is raised.
        """
        for attempt in range(1, REQUEST_TRIES + 1):
            self._request_delay()
            try:
                res = requests.get(url, params=self._eutils_params(params), timeout=timeout)
                res.raise_for_status()
                return read(res)
            except (requests.exceptions.RequestException, ET.ParseError, FetchFailed) as e:
                # A request error quotes the address that was asked, and that address holds the API key.
                # The error is not chained either: a traceback would print the original text.
                error = str(e).replace(self.ncbi_api_key, "***") if self.ncbi_api_key else str(e)
                if attempt == REQUEST_TRIES:
                    raise FetchFailed(error) from None
                logger.warning(f"Request error, try {attempt} of {REQUEST_TRIES}: {error}")
                sleep(5 * attempt)

    @staticmethod
    def _read_esearch(res):
        """(count, WebEnv, query key) of an esearch answer."""
        search_root = ET.fromstring(res.text)
        if search_root.find("ERROR") is not None:
            raise FetchFailed(f"esearch error: {search_root.find('ERROR').text}")
        count_el = search_root.find("Count")
        if count_el is None or int(count_el.text) == 0:
            return 0, None, None
        return int(count_el.text), search_root.find("WebEnv").text, search_root.find("QueryKey").text

    def _runs_for_term(self, term):
        """The run-level metadata NCBI eutils has for an esearch term: a list, empty when it finds none.

        Of a study with more runs than parse() uses, only the ones it uses: the answer is read a
        page at a time from its end, back to the page that completes the last MAX_ENTRY_ROWS rows
        of the entry. Read whole, a study of 2.7 million experiments takes 5,400 requests and
        more than a day, and its entry of 9 GB is more than the cache can store.
        """
        count, webenv, query_key = self._ask(
            ESEARCH_URL,
            {
                "db": "sra",
                "term": term,
                "retmax": 0,
                "usehistory": "y",
            },
            60,
            self._read_esearch,
        )

        pages = []
        rows = 0
        end = count
        retmax = 500

        # The entry's last row is the list row, so parse() uses one run fewer than MAX_ENTRY_ROWS
        while end > 0 and rows < MAX_ENTRY_ROWS - 1:
            retstart = max(0, end - retmax)
            # efetch sends text/xml with no charset, so res.text would decode the UTF-8 body as Latin-1
            batch = self._ask(
                EFETCH_URL,
                {
                    "db": "sra",
                    "WebEnv": webenv,
                    "query_key": query_key,
                    "retstart": retstart,
                    "retmax": end - retstart,
                },
                120,
                lambda res: self._parse_efetch_xml(res.content),
            )
            pages.append(batch)
            rows += len(batch)
            end = retstart

        return [row for batch in reversed(pages) for row in batch]

    def _fetch_study_metadata(self, study_acc, bio_project=None):
        """Fetch run-level metadata for a study from NCBI eutils.

        Tries the study accession first, falls back to BioProject if available. Returns None when
        NCBI has no run under either. Raises FetchFailed when neither gave a run and one of them
        could not be asked: "no run" is cached, so it must not stand for a request that failed.
        """
        search_terms = [f"{study_acc}[Accession]"]
        if bio_project and bio_project != "-":
            search_terms.append(f"{bio_project}[BioProject]")

        failure = None
        for term in search_terms:
            try:
                all_data = self._runs_for_term(term)
            except FetchFailed as e:
                logger.warning(f"Request error for {study_acc} ({term}): {e}")
                failure = e
                continue
            if all_data:
                return all_data
            logger.debug(f"No results for {study_acc} with term: {term}")

        if failure:
            raise FetchFailed(str(failure))
        return None

    # API
    def query_sra(self, study_info):
        """(accession, JSON of the study's runs followed by its list row) for the cache. A study NCBI
        has no run for is cached with its list row alone. None when NCBI could not be asked, so that
        nothing is cached: the next crawl asks again."""
        study_acc = study_info[0]
        logger.debug(f"Current Study: {study_acc}")
        if study_acc == "-":
            return (study_acc, json.dumps(None))

        bio_project = study_info[7] if len(study_info) > 7 else None

        ftp_info = {}
        if study_info[0] != "-":
            ftp_info["ftp_acc"] = study_info[0]
        if study_info[1] != "-":
            ftp_info["ftp_type"] = study_info[1]
        if study_info[3] != "-":
            ftp_info["ftp_updated"] = study_info[3]
        if study_info[4] != "-":
            ftp_info["ftp_published"] = study_info[4]
        if study_info[5] != "-":
            ftp_info["ftp_experiment"] = study_info[5]
        if study_info[6] != "-":
            ftp_info["ftp_sample"] = study_info[6]
        if study_info[7] != "-":
            ftp_info["ftp_bioProject"] = study_info[7]
        if study_info[8] != "-":
            ftp_info["ftp_replacedBy"] = study_info[8]

        try:
            data = self._fetch_study_metadata(study_acc, bio_project)
        except Exception as e:
            logger.error(f"Error for {study_acc}: {e}")
            return None

        # The list row tells the next crawl which state of the study the entry was fetched in
        return (study_acc, json.dumps((data or []) + [ftp_info]))

    def read_live_studies(self):
        """The live STUDY rows of SRA_Accessions.tab.

        The file lists every SRA object (36 GB), so it is read in chunks and only the
        study rows are kept. Each study's Visibility and Received go to `study_access`
        rather than the cache, so that parse() has them for cached studies too.

        NCBI writes the file without quoting, and a center name or alias can start with a
        double quote. Read as a quoted field, such a value runs on over tabs and line ends
        to the next double quote in the file, and every row in between is lost: 1.8 million
        rows of the 2026-12-24 file, 4,205 live studies among them. So quoting is off.
        """
        studies = pd.concat(
            chunk[(chunk["Status"] == "live") & (chunk["Type"] == "STUDY")]
            for chunk in pd.read_csv(
                "SRA_Accessions.tab",
                sep="\t",
                quoting=csv.QUOTE_NONE,
                usecols=STUDY_COLUMNS + ["Received", "Visibility"],
                chunksize=1_000_000,
            )
        )
        self.study_access = dict(zip(studies["Accession"], zip(studies["Visibility"], studies["Received"])))
        return studies

    def _fetched_with(self):
        """accession -> the list's Updated value that its cache entry was fetched with.

        Read from the end of each entry, where its list row is. "" for an entry without one: a
        study cached as "no run" before such entries kept their list row.
        """
        con = sqlite3.connect(self.path + "/" + self.SQL_DB)
        try:
            return {
                accession: (found[-1] if (found := FTP_UPDATED.findall(tail)) else "")
                for accession, tail in con.execute("SELECT _id, substr(data, -1000) FROM cache")
            }
        finally:
            con.close()

    def _fetch_studies(self, accession_list):
        """Yield query_sra's cache entry for each study of the list, as the studies are fetched.
        `self.failed` counts the studies NCBI could not be asked for, which get no entry."""
        self.failed = 0
        count = 0

        logger.info("Retrieving Individual Study Metadata from API")

        threads = KEYED_THREADS if self.ncbi_api_key else THREADS
        studies = iter(accession_list)
        start = time.time()
        with ThreadPoolExecutor(max_workers=threads) as pool:
            # Two studies a thread are under way or waiting, and an entry is yielded, and so cached,
            # when its study is done. Taken in list order (pool.map), the entries of all the studies
            # fetched after a slow one waited for it in memory, lost if the crawl stopped before.
            pending = {pool.submit(self.query_sra, study) for study in islice(studies, 2 * threads)}
            while pending:
                done, pending = wait(pending, return_when=FIRST_COMPLETED)
                pending.update(pool.submit(self.query_sra, study) for study in islice(studies, len(done)))
                for future in done:
                    item = future.result()
                    if item is None:
                        self.failed += 1
                    else:
                        yield item
                    count += 1
                    # NCBI is down, or refuses the API key: do not go through the whole list that way
                    if count == MIN_FAILED and self.failed == count:
                        pool.shutdown(wait=False, cancel_futures=True)
                        raise RuntimeError(f"NCBI could not be asked for any of the first {count} studies")
                    if count % 1000 == 0:
                        end = time.time()
                        logger.info("Retrieved {} Studies, 1000 in {} seconds".format(count, end - start))
                        start = time.time()

        logger.info("Asked NCBI for %s studies, %s could not be fetched", count, self.failed)

    def load_cache(self):
        fileloc = "https://ftp.ncbi.nlm.nih.gov/sra/reports/Metadata/SRA_Accessions.tab"
        self._download_file(fileloc, "SRA_Accessions.tab")

        logger.info("Retrieving Studies from SRA_Accessions.tab")

        filtered = self.read_live_studies()
        accession_list = filtered[STUDY_COLUMNS].values.tolist()

        # Used for testing small chunks of data
        if self.DATA_LIMIT:
            accession_list = accession_list[: self.DATA_LIMIT]

        logger.info("Total Studies Found: {}".format(len(accession_list)))

        # A study that could not be fetched has no entry, so the next crawl's update asks for it
        yield from self._fetch_studies(accession_list)

    def parse(self, studies):
        logger.info("Parsing Individual Study Metadata")

        count = 0
        too_big = 0

        for study in studies:
            count += 1
            if count % 1000 == 0:
                logger.info(f"Studies Parsed: {count}")

            study_metadata = json.loads(study[1])

            # No run: null in older entries, the list row alone in newer ones
            if study_metadata is None:
                continue
            if len(study_metadata) < 2:
                continue

            logger.debug(f"Study: {study[0]} - {len(study_metadata) - 1} runs")

            if len(study_metadata) > MAX_ENTRY_ROWS:
                logger.info(f"{study[0]} has more than {MAX_ENTRY_ROWS} records: {len(study_metadata)}")
                study_metadata = study_metadata[-MAX_ENTRY_ROWS:]
                too_big += 1

            ftp_info = study_metadata.pop()
            output = {
                "@context": "https://schema.org/",
                "includedInDataCatalog": {
                    "@type": "DataCatalog",
                    "name": "NCBI Sequence Read Archive (NCBI SRA)",
                    "url": "https://www.ncbi.nlm.nih.gov/sra/",
                    "versionDate": datetime.date.today().strftime("%Y-%m-%d"),
                },
                "@type": "Dataset",
            }
            # Top Level Study Data
            if accession := ftp_info.get("ftp_acc"):
                output["_id"] = "NCBI_SRA_" + accession
                output["url"] = "https://www.ncbi.nlm.nih.gov/sra/" + accession
                output["includedInDataCatalog"]["archivedAt"] = output["url"]
            if updated := ftp_info.get("ftp_updated"):
                output["dateModified"] = datetime.datetime.strptime(updated, "%Y-%m-%dT%H:%M:%SZ").strftime("%Y-%m-%d")
            if published := ftp_info.get("ftp_published"):
                output["datePublished"] = datetime.datetime.strptime(published, "%Y-%m-%dT%H:%M:%SZ").strftime(
                    "%Y-%m-%d"
                )
            if replaced_by := ftp_info.get("ftp_replacedBy"):
                output["sameAs"] = replaced_by
            if accession:
                output["identifier"] = [accession]

            # SRA data is public or dbGaP controlled-access
            visibility, received = self.study_access.get(accession, (None, None))
            if isinstance(visibility, str) and visibility.strip() not in ("", "-"):
                if visibility.strip() == "public":
                    output["conditionsOfAccess"] = "Open"
                    output["isAccessibleForFree"] = True
                else:
                    output["conditionsOfAccess"] = "Restricted"
            if isinstance(received, str) and re.match(r"\d{4}-\d{2}-\d{2}", received):
                output["dateCreated"] = received[:10]

            is_based_on = []
            run_files = []
            species_list = []
            seen_species = set()
            measurement_technique_list = []
            seen_measurements_techniques = set()
            author_list = []
            sample_collection_items = []
            seen_samples = set()
            aggregate_data = {
                "sex": set(),
                "cellType": set(),
                "developmentalStage": set(),
                "associatedGenotype": set(),
                "associatedPhenotype": set(),
                "sampleType": set(),
                "anatomicalStructure": set(),
                "instrument": set(),
            }
            health_condition_set = set()
            isolation_sources = {}
            countries = {}
            dates_collected = []
            pmids = set()
            dbgap_studies = {}

            for run_metadata in study_metadata:
                if study_title := run_metadata.get("study_title"):
                    output["name"] = study_title
                if study_abstract := run_metadata.get("study_abstract"):
                    output["description"] = study_abstract

                # The submitting organization; Organization/Name is never a person.
                # Its contact's e-mail address is left out.
                author_dict = {"@type": "Organization"}
                if organisation := run_metadata.get("organisation"):
                    author_dict["name"] = organisation
                if author_dict.get("name") and author_dict not in author_list:
                    author_list.append(author_dict)

                # distribution: each run's normalized SRA file
                if (file_url := run_metadata.get("sra_file_url")) and len(run_files) < MAX_RUN_FILES:
                    run_file = {
                        "@type": "DataDownload",
                        "name": run_metadata.get("run"),
                        "contentUrl": file_url,
                    }
                    if size := file_size(run_metadata.get("sra_file_size")):
                        run_file["contentSize"] = size
                    if re.match(r"\d{4}-\d{2}-\d{2}", file_date := run_metadata.get("sra_file_date") or ""):
                        run_file["dateModified"] = file_date[:10]
                    if run_file not in run_files:
                        run_files.append(run_file)

                # species: the sample's organism, and the host it came from
                taxon_names = [run_metadata.get("taxon_name")]
                taxon_names += [clean_attribute(run_metadata.get(tag)) for tag in HOST_TAGS]
                for taxon_name in taxon_names:
                    if taxon_name and taxon_name not in seen_species:
                        species_dict = {"@type": "DefinedTerm", "name": taxon_name}
                        seen_species.add(taxon_name)
                        species_list.append(species_dict)

                # where and when the samples were collected
                if geo_loc_name := clean_attribute(run_metadata.get("geo_loc_name")):
                    # INSDC geo_loc_name is "country[:region, locality]", the country from a fixed list
                    if country := geo_loc_name.split(":")[0].strip():
                        countries.setdefault(country.casefold(), country)
                if collection_date := clean_attribute(run_metadata.get("collection_date")):
                    dates_collected.extend(collection_dates(collection_date))

                pmids.update(run_metadata.get("study_pubmed_ids") or [])
                # dbGaP studies (controlled access) put their accession on every sample
                if match := re.match(r"phs\d+", clean_attribute(run_metadata.get("gap_accession")) or ""):
                    dbgap_studies.setdefault(match.group(0), None)

                # measurement techniques: the library's strategy, then its source and selection
                techniques = [run_metadata.get("library_strategy")] + [
                    value
                    for field in LIBRARY_TECHNIQUE_FIELDS
                    if (value := clean_attribute(run_metadata.get(field)))
                    and value.casefold() != "other"
                ]
                for measurement_technique in techniques:
                    if measurement_technique and measurement_technique not in seen_measurements_techniques:
                        measurement_technique_dict = {"@type": "DefinedTerm", "name": measurement_technique}
                        seen_measurements_techniques.add(measurement_technique)
                        measurement_technique_list.append(measurement_technique_dict)

                for tag, value in run_metadata.items():
                    if tag.casefold().replace(" ", "_") == "isolation_source" and (value := clean_attribute(value)):
                        isolation_sources.setdefault(value.casefold(), value)

                # runs
                run_dict = {"@type": "CreativeWork"}
                if run_accession := run_metadata.get("run"):
                    run_dict["identifier"] = run_accession
                    run_dict["additionalType"] = {
                        "@type": "DefinedTerm",
                        "name": "Run",
                        "url": "http://purl.obolibrary.org/obo/NCIT_C47911",
                        "identifier": "C47911",
                        "inDefinedTermSet": "NCIT",
                    }
                    run_dict["url"] = "https://www.ncbi.nlm.nih.gov/sra/" + run_accession
                if published := run_metadata.get("published"):
                    try:
                        run_dict["datePublished"] = datetime.datetime.strptime(
                            published, "%Y-%m-%d %H:%M:%S"
                        ).strftime("%Y-%m-%d")
                    except ValueError:
                        pass
                if bool(run_dict) and run_dict not in is_based_on:
                    is_based_on.append(run_dict)

                # experiments
                experiment_dict = {"@type": "CreativeWork"}
                if experiment_accession := run_metadata.get("experiment_accession"):
                    experiment_dict["identifier"] = experiment_accession
                    experiment_dict["url"] = "https://www.ncbi.nlm.nih.gov/sra/" + experiment_accession
                if experiment_title := run_metadata.get("experiment_title"):
                    experiment_dict["name"] = experiment_title
                if experiment_desc := run_metadata.get("experiment_desc"):
                    experiment_dict["description"] = experiment_desc
                if bool(experiment_dict) and experiment_dict not in is_based_on:
                    experiment_dict["additionalType"] = {
                        "@type": "DefinedTerm",
                        "name": "Experiment",
                        "url": "http://purl.obolibrary.org/obo/NCIT_C42790",
                        "identifier": "C42790",
                        "inDefinedTermSet": "NCIT",
                    }
                    is_based_on.append(experiment_dict)

                # Collect sample info for SampleCollection
                biosample_id = run_metadata.get("biosample_accession")
                sample_acc = run_metadata.get("sample_accession")
                sample_key = biosample_id or sample_acc
                if sample_key and sample_key not in seen_samples:
                    seen_samples.add(sample_key)
                    if biosample_id:
                        sample_item = {
                            "@type": "Sample",
                            "identifier": biosample_id,
                            "url": f"https://www.ncbi.nlm.nih.gov/biosample/{biosample_id}",
                            "_id": biosample_id.casefold(),
                        }
                        if sample_acc:
                            sample_item["additionalIdentifier"] = sample_acc
                    else:
                        sample_item = {
                            "@type": "Sample",
                            "identifier": sample_acc,
                            "url": f"https://www.ncbi.nlm.nih.gov/sra/{sample_acc}",
                            "_id": sample_acc.casefold(),
                        }
                    if sample_title := run_metadata.get("sample_title"):
                        sample_item["name"] = sample_title
                    # HapMap sample IDs are the Coriell IDs (e.g. NA12878) of the same sample
                    if hapmap_id := run_metadata.get("HapMap sample ID"):
                        if srs_id := sample_item.get("additionalIdentifier"):
                            sample_item["additionalIdentifier"] = [srs_id, hapmap_id]
                        else:
                            sample_item["additionalIdentifier"] = hapmap_id
                    sample_collection_items.append(sample_item)

                # instruments
                if model := run_metadata.get("model"):
                    if model.casefold() not in INVALID_SAMPLE_VALUES:
                        aggregate_data["instrument"].add(model)

                # Collect aggregate values from sample attributes
                for attr_tag, agg_field in AGGREGATE_ATTR_MAP.items():
                    if val := run_metadata.get(attr_tag):
                        val_clean = val.strip()
                        if val_clean.casefold() not in INVALID_SAMPLE_VALUES and not val_clean.casefold().startswith("missing:"):
                            aggregate_data[agg_field].add(val_clean)

                # Collect dataset-level fields from sample attributes
                for attr_tag, ds_field in DATASET_ATTR_MAP.items():
                    if val := run_metadata.get(attr_tag):
                        val_clean = val.strip()
                        if val_clean.casefold() not in INVALID_SAMPLE_VALUES and not val_clean.casefold().startswith("missing:"):
                            health_condition_set.add(val_clean)

            if bio_project := ftp_info.get("ftp_bioProject"):
                bio_project_dict = {
                    "@type": "CreativeWork",
                    "identifier": bio_project,
                    "url": f"https://www.ncbi.nlm.nih.gov/bioproject/{bio_project}",
                    "includedInDataCatalog": {
                        "@type": "DataCatalog",
                        "name": "NCBI BioProject",
                        "url": "https://www.ncbi.nlm.nih.gov/bioproject/",
                    },
                }
                # SRA studies are registered from their BioProject and almost always carry its title
                if study_name := output.get("name"):
                    bio_project_dict["name"] = study_name
                is_based_on.insert(0, bio_project_dict)

            def sanitize_json_string(json_string):
                # Replace single quotes with double quotes
                json_string = json_string.replace("'", '"')

                # Remove any trailing commas (common mistake in JSON)
                json_string = re.sub(r",\s*}", "}", json_string)
                json_string = re.sub(r",\s*]", "]", json_string)

                return json_string

            def remove_duplicates_and_limit(items, limit=100):
                seen = set()
                unique_items = []
                for item in items:
                    sanitized_item = sanitize_json_string(json.dumps(item))
                    if sanitized_item not in seen:
                        seen.add(sanitized_item)
                        unique_items.append(item)
                    if len(unique_items) == limit:
                        break
                return unique_items

            if len(is_based_on):
                try:
                    is_based_on = remove_duplicates_and_limit(is_based_on, limit=100)
                except Exception as e:
                    logger.error(f"Error while processing isBasedOn: {e}")
                    is_based_on = []

                if len(is_based_on) > 100:
                    is_based_on = is_based_on[:100]

                output["isBasedOn"] = is_based_on
            if len(author_list):
                output["author"] = author_list
            if len(species_list):
                output["species"] = species_list
            if accession:
                # The Run Selector lists and links every run of the study, including dbGaP ones
                run_selector = {
                    "@type": "DataDownload",
                    "name": "SRA Run Selector",
                    "description": "Table of the study's runs, with their metadata and download links",
                    "contentUrl": RUN_SELECTOR_URL.format(accession),
                }
                if date_modified := output.get("dateModified"):
                    run_selector["dateModified"] = date_modified
                output["distribution"] = [run_selector] + run_files
            if countries:
                output["spatialCoverage"] = [
                    {"@type": "AdministrativeArea", "name": country, "locationType": "collection"}
                    for country in sorted(countries.values())
                ]
            if dates_collected:
                output["temporalCoverage"] = {
                    "@type": "TemporalInterval",
                    "startDate": min(dates_collected),
                    "endDate": max(dates_collected),
                }
            if pmids:
                output["pmids"] = ",".join(sorted(pmids, key=int))
            if dbgap_studies:
                output["usageInfo"] = [
                    {
                        "@type": "CreativeWork",
                        "name": f"dbGaP study {study}",
                        "url": DBGAP_STUDY_URL.format(study),
                    }
                    for study in dbgap_studies
                ]
            if len(measurement_technique_list):
                output["measurementTechnique"] = measurement_technique_list
            if isolation_sources:
                output["keywords"] = list(isolation_sources.values())[:MAX_ISOLATION_SOURCES]
            if health_condition_set:
                output["healthCondition"] = [{"@type": "DefinedTerm", "name": v} for v in sorted(health_condition_set)]

            if sample_collection_items:
                sample_collection = {
                    "@type": "SampleCollection",
                    "itemListElement": sample_collection_items,
                    "numberOfItems": {
                        "@type": "QuantitativeValue",
                        "value": len(sample_collection_items),
                        "unitText": "sample",
                    },
                }

                # Build aggregateElement from collected sample attributes
                aggregate_element = {"@type": "Sample"}
                if aggregate_data["sex"]:
                    aggregate_element["sex"] = sorted(aggregate_data["sex"])
                if aggregate_data["cellType"]:
                    aggregate_element["cellType"] = [
                        {"@type": "DefinedTerm", "name": v} for v in sorted(aggregate_data["cellType"])
                    ]
                if aggregate_data["developmentalStage"]:
                    aggregate_element["developmentalStage"] = [
                        {"@type": "DefinedTerm", "name": v} for v in sorted(aggregate_data["developmentalStage"])
                    ]
                if aggregate_data["associatedGenotype"]:
                    aggregate_element["associatedGenotype"] = sorted(aggregate_data["associatedGenotype"])
                if aggregate_data["associatedPhenotype"]:
                    aggregate_element["associatedPhenotype"] = [
                        {"@type": "DefinedTerm", "name": v} for v in sorted(aggregate_data["associatedPhenotype"])
                    ]
                if aggregate_data["sampleType"]:
                    aggregate_element["sampleType"] = [
                        {"@type": "DefinedTerm", "name": v} for v in sorted(aggregate_data["sampleType"])
                    ]
                if aggregate_data["anatomicalStructure"]:
                    aggregate_element["anatomicalStructure"] = [
                        {"@type": "DefinedTerm", "name": v} for v in sorted(aggregate_data["anatomicalStructure"])
                    ]
                if aggregate_data["instrument"]:
                    aggregate_element["instrument"] = [
                        {"@type": "DefinedTerm", "name": v} for v in sorted(aggregate_data["instrument"])
                    ]

                if aggregate_element:
                    sample_collection["aggregateElement"] = aggregate_element

                output["sample"] = sample_collection

            yield output

        logger.info(f"Finished Parsing {count} Studies")
        logger.info(f"Total large documents: {too_big}")

    def update_cache(self):
        fileloc = "https://ftp.ncbi.nlm.nih.gov/sra/reports/Metadata/SRA_Accessions.tab"
        self._download_file(fileloc, "SRA_Accessions.tab")

        logger.info("Retrieving Studies from SRA_Accessions.tab")

        filtered = self.read_live_studies()

        # A study is fetched when it has no cache entry, or when the list gives it a later Updated
        # than the one its entry was fetched with. NCBI adds studies and changes to the list weeks
        # late, dated as of the event, so "later than the last crawl" would miss them. Studies
        # without an entry come first: a crawl that is stopped has at least those.
        fetched_with = filtered["Accession"].map(self._fetched_with())
        new = fetched_with.isna()
        changed = ~new & (filtered["Updated"] > fetched_with.fillna(""))
        accession_list = (
            filtered[new][STUDY_COLUMNS].values.tolist() + filtered[changed][STUDY_COLUMNS].values.tolist()
        )
        logger.info(
            "Total Studies Found: %s (%s without a cache entry, %s changed since they were fetched)",
            len(accession_list),
            new.sum(),
            changed.sum(),
        )

        if self.DATA_LIMIT:
            accession_list = accession_list[: self.DATA_LIMIT]

        yield from self._fetch_studies(accession_list)

        # The studies fetched are in the cache by now, and the next crawl asks only for the rest.
        # Without too many of them this crawl is not saved.
        if self.failed > max(MIN_FAILED, MAX_FAILED_SHARE * len(accession_list)):
            raise RuntimeError(f"NCBI could not be asked for {self.failed} of {len(accession_list)} studies")

        self.insert_last_updated(self.list_day)
