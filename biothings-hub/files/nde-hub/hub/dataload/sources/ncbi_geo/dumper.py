import glob
import os
import tempfile
import time
from datetime import datetime, timedelta, timezone

import biothings
import biothings.hub.dataload.dumper as dumper
import config
import requests
from Bio import Entrez
from config import GEO_API_KEY, GEO_EMAIL
from utils import retry

from .parser import record_path

biothings.config_for_app(config)


class NCBI_Geo_Dumper(dumper.BaseDumper):
    """
    Saves every GEO series, sample and platform record as a SOFT text file (view=brief: no data tables).

    The first dump, and a forced one, fetches every series and platform; a dump biothings forces after a failed one
    doesn't. A later dump fetches the series and platforms updated since the previous release, the series of
    samples updated since then, and new ones; post_dump hard-links the previous release's other records, and those
    this dump failed to download, into the new release. The previous release is the last successful dump's or,
    after a failed or cancelled dump, the newest release folder holding the MARKER file that post_dump writes last.
    A series is fetched as its SERIES record (targ=self) and its SAMPLE records (targ=gsm); a SuperSeries as its
    SERIES record alone.
    """

    Entrez.email = GEO_EMAIL
    Entrez.api_key = GEO_API_KEY
    SRC_NAME = "ncbi_geo"
    SRC_ROOT_FOLDER = os.path.join(config.DATA_ARCHIVE_ROOT, SRC_NAME)
    SCHEDULE = "0 17 1 1,4,7,10 *"  # 1st day of Jan, Apr, Jul, Oct at 17:00 UTC
    MAX_PARALLEL_DUMP = 5
    ACCESSIONS_PER_JOB = 1000
    # gds UIDs encode the accession number: GPL1234 -> 100001234, GSE1234 -> 200001234, GSM1234 -> 300001234
    UID_OFFSETS = {"GPL": 100000000, "GSE": 200000000, "GSM": 300000000}
    RELEASE_FORMAT = "%Y-%m-%dT%H:%M:%SZ"
    # Entrez can index a GEO update days after it is made.
    UDAT_MARGIN_DAYS = 14
    # NCBI asks for at most 3 requests a second: each worker starts one at most every 5/3 s.
    REQUEST_INTERVAL = MAX_PARALLEL_DUMP / 3
    PLATFORM_ID_LISTS = ("!Platform_sample_id", "!Platform_series_id")
    SUPERSERIES = "!Series_relation = SuperSeries of: "
    MARKER = "COMPLETE"

    # Set by create_todump_list for post_dump.
    previous_folder = None
    listed = frozenset()
    todo = frozenset()

    def prepare_client(self):
        # one session per dump process, so acc.cgi connections get reused
        self.client = requests.Session()

    def release_client(self):
        if self._state["client"]:
            self.client.close()
            self.client = None

    def remote_is_better(self, remotefile, localfile):
        return True

    def set_release(self):
        self.release = datetime.now(timezone.utc).strftime(self.RELEASE_FORMAT)

    @retry(5, 5)
    def esearch(self, term, retstart=0, retmax=0):
        handle = Entrez.esearch(db="gds", term=term, retstart=retstart, retmax=retmax)
        record = Entrez.read(handle)
        handle.close()
        count = int(record["Count"])
        if retmax and retstart < count and not record["IdList"]:
            raise RuntimeError(f"No UIDs at {retstart} of {count} for {term}")
        return count, record["IdList"]

    # a listing taken while Entrez adds records can miss or repeat UIDs
    @retry(3, 60)
    def search(self, prefix, term=None):
        """gds UIDs of the GPL, GSE or GSM records matching term."""
        term = f"{prefix}[ETYP] AND {term}" if term else f"{prefix}[ETYP]"
        count, _ = self.esearch(term)
        uids = []
        for retstart in range(0, count, 9999):
            uids += self.esearch(term, retstart, 9999)[1]
        if len(set(uids)) != count:
            raise RuntimeError(f"{len(set(uids))} UIDs listed of {count} for {term}")
        return uids

    def accessions(self, prefix, uids):
        return {f"{prefix}{int(uid) - self.UID_OFFSETS[prefix]}" for uid in uids}

    @retry(5, 5)
    def sample_series(self, uids):
        """Accessions of the series that the samples with these gds UIDs belong to."""
        handle = Entrez.esummary(db="gds", id=",".join(uids))
        # a sample withdrawn since the search comes back as an error string
        summaries = [summary for summary in Entrez.read(handle, ignore_errors=True) if isinstance(summary, dict)]
        handle.close()
        if not summaries:
            raise RuntimeError(f"No summaries for {len(uids)} samples from {uids[0]}")
        return {f"GSE{number}" for summary in summaries for number in summary["GSE"].split(";") if number}

    def previous_release(self):
        """
        Data folder of the last successful dump and the date to fetch updates from; after a failed or cancelled
        dump, those of the newest release folder with a MARKER file. None without one.
        """
        download = self.src_doc.get("download", {})
        folder, release = download.get("data_folder"), download.get("release")
        if download.get("status") != "success":
            marked = sorted(glob.glob(os.path.join(self.src_root_folder, "*", self.MARKER)))
            folder = os.path.dirname(marked[-1]) if marked else None
            release = os.path.basename(folder) if folder else None
        if not folder or not os.path.isdir(os.path.join(folder, "gse")):
            return None
        try:
            released = datetime.strptime(release, self.RELEASE_FORMAT)
        except (TypeError, ValueError):
            return None
        return folder, released - timedelta(days=self.UDAT_MARGIN_DAYS)

    def updated_since(self, since):
        """Series and platforms updated since `since`, and the series of samples updated since then."""
        window = f"{since:%Y/%m/%d}:3000[UDAT]"
        updated = {acc for prefix in ("GSE", "GPL") for acc in self.accessions(prefix, self.search(prefix, window))}
        sample_uids = self.search("GSM", window)
        self.logger.info(f"Updated since {since:%Y-%m-%d}: {len(updated)} series/platforms, {len(sample_uids)} samples")
        for i in range(0, len(sample_uids), 500):
            updated |= self.sample_series(sample_uids[i : i + 500])
        return updated

    def create_todump_list(self, force=False, **kwargs):
        self.set_release()  # so we can generate new_data_folder
        self.listed = frozenset(self.accessions("GSE", self.search("GSE")) | self.accessions("GPL", self.search("GPL")))
        self.previous_folder, todo = None, self.listed
        # biothings forces the dump after a failed or interrupted one; that one is incremental
        full = force and self.src_doc.get("download", {}).get("status") not in ("failed", "downloading")
        previous = None if full else self.previous_release()
        if previous:
            self.previous_folder, since = previous
            known = set()
            for kind in ("gse", "gpl"):
                for _, _, files in os.walk(os.path.join(self.previous_folder, kind)):
                    known.update(name[:-4] for name in files if name.endswith(".txt"))
            new = self.listed - known
            todo = self.listed & (self.updated_since(since) | new)
            self.logger.info(f"{len(new)} series and platforms new since {self.previous_folder}")
        self.todo = frozenset(todo)
        self.logger.info(f"{len(self.listed)} series and platforms listed, {len(self.todo)} to download")
        accs = sorted(self.todo, key=lambda acc: (acc[:3], int(acc[3:])))
        for i in range(0, len(accs), self.ACCESSIONS_PER_JOB):
            self.to_dump.append({"remote": accs[i : i + self.ACCESSIONS_PER_JOB], "local": self.new_data_folder})

    @retry(5, 5)
    def fetch(self, acc, targ):
        """A record (targ=self) or a series' samples (targ=gsm) in SOFT; view=brief omits the data tables."""
        url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ={targ}&form=text&view=brief"
        started = time.monotonic()
        resp = self.client.get(url, timeout=300)
        resp.raise_for_status()
        time.sleep(max(0, started + self.REQUEST_INTERVAL - time.monotonic()))
        # GEO sends geo/text with no charset, so resp.text would decode the UTF-8 body as Latin-1
        text = resp.content.decode("utf-8", errors="replace")
        # an unknown or deleted accession gets an HTML page with HTTP 200
        if not text.startswith("^"):
            raise RuntimeError(f"{acc} targ={targ}: not SOFT text: {text[:60]!r}")
        return text

    def split_family(self, text):
        """
        Split a SOFT family stream into its records, yielding (accession, record_text).
        Each record runs from its "^TYPE = ACC" header to the next one.
        """
        acc, lines = None, []
        for line in text.splitlines():
            if line.startswith("^"):
                if acc:
                    yield acc, "\n".join(lines) + "\n"
                _, _, value = line.partition("=")
                acc = value.strip()
                lines = [line]
            elif acc:
                lines.append(line)
        if acc:
            yield acc, "\n".join(lines) + "\n"

    @staticmethod
    def sample_ids(lines):
        return [line.partition("=")[2].strip() for line in lines if line.startswith("!Series_sample_id")]

    def write_record(self, path, text):
        """
        Write via a uniquely named temp file in the destination dir, then rename.
        A sample shared by several series is written by several dump processes at once;
        os.replace is atomic, so readers only ever see a complete file.
        Replacing also leaves a record hard-linked from the previous release unchanged there.
        The temp file is not named .txt, so one orphaned by a killed process is not parsed.
        """
        fd, tmp = tempfile.mkstemp(dir=os.path.dirname(path), prefix=".tmp-", suffix=".part")
        try:
            with os.fdopen(fd, "w", encoding="utf-8") as f:
                f.write(text)
            os.replace(tmp, path)
        except BaseException:
            if os.path.exists(tmp):
                os.unlink(tmp)
            raise

    def save(self, folder, acc, superseries_alone=True):
        """
        Save a platform, or a series with its samples. A SuperSeries' samples are its SubSeries' samples, so it
        is saved alone unless superseries_alone is False. Fetching the series and its samples (targ=self, then
        targ=gsm) skips the PLATFORM records of targ=all, which list every sample on the platform.
        A series whose samples fail to download is saved alone; complete_samples tries them again.
        """
        record = self.fetch(acc, "self")
        texts = [record]
        samples = self.sample_ids(record.splitlines()) if acc.startswith("GSE") else []
        # targ=gsm is empty for a series with no samples
        if samples and not (superseries_alone and self.SUPERSERIES in record):
            try:
                family = self.fetch(acc, "gsm")
            except Exception as e:
                # GEO returns 502 after 30 s for a series of over about 10,000 samples
                self.logger.error(f"Error downloading the samples of {acc}: {e}")
            else:
                if missing := set(samples) - {a for a, _ in self.split_family(family)}:
                    self.logger.warning(f"{acc}: {len(missing)} of {len(samples)} samples missing from targ=gsm")
                texts.append(family)
        for text in texts:
            for rec_acc, rec_text in self.split_family(text):
                if rec_acc[:3] not in ("GSE", "GSM", "GPL"):
                    continue
                if rec_acc.startswith("GPL"):
                    # A PLATFORM record lists every sample and series on the platform; drop those lists.
                    lines = rec_text.splitlines(keepends=True)
                    rec_text = "".join(line for line in lines if not line.startswith(self.PLATFORM_ID_LISTS))
                path = record_path(folder, rec_acc)
                os.makedirs(os.path.dirname(path), exist_ok=True)
                self.write_record(path, rec_text)

    def download(self, remoteurl, localfile):
        for acc in remoteurl:
            self.logger.info(f"Downloading {acc}")
            try:
                self.save(localfile, acc)
            except Exception as e:
                self.logger.error(f"Error downloading {acc}: {e}")

    def link_unchanged(self):
        """
        Hard-link the previous release's records that this dump didn't download into the new release, in the
        current layout. A link adds only a directory entry, and write_record replaces a file rather than writing
        into it, so the previous release never changes. A record this dump failed to download keeps its previous
        copy. Series and platforms no longer listed are left out.
        """
        new, made, linked, dropped = self.new_data_folder, set(), 0, []
        for root, _, files in os.walk(self.previous_folder):
            for name in files:
                if not name.endswith(".txt"):
                    continue
                acc = name[:-4]
                if not acc.startswith("GSM") and acc not in self.listed:
                    dropped.append(acc)
                    continue
                path = record_path(new, acc)
                if (folder := os.path.dirname(path)) not in made:
                    os.makedirs(folder, exist_ok=True)
                    made.add(folder)
                try:
                    os.link(os.path.join(root, name), path)
                    linked += 1
                except FileExistsError:
                    pass
        self.logger.info(f"Linked {linked} records from {self.previous_folder}")
        self.logger.info(f"Left out {len(dropped)} series and platforms no longer listed: {' '.join(sorted(dropped))}")

    def complete_samples(self):
        """
        Download the samples of a series saved this dump that lacks some: a SuperSeries saved alone, or a series
        whose samples failed to download.
        """
        folder = self.new_data_folder
        for acc in sorted(acc for acc in self.todo if acc.startswith("GSE")):
            path = record_path(folder, acc)
            if not os.path.exists(path):
                continue
            with open(path, encoding="utf-8") as f:
                samples = self.sample_ids(f)
            if missing := [gsm for gsm in samples if not os.path.exists(record_path(folder, gsm))]:
                self.logger.warning(f"{acc}: {len(missing)} of {len(samples)} samples missing, downloading them")
                try:
                    self.save(folder, acc, superseries_alone=False)
                except Exception as e:
                    self.logger.error(f"Error downloading {acc}: {e}")

    def post_dump(self, *args, **kwargs):
        if not self.listed:
            raise RuntimeError("post_dump needs create_todump_list's listing: run the dump and post steps together")
        folder = self.new_data_folder
        if failed := sorted(acc for acc in self.todo if not os.path.exists(record_path(folder, acc))):
            self.logger.warning(
                f"Not downloaded: {len(failed)} of {len(self.todo)} series and platforms: {' '.join(failed[:50])}"
            )
        if self.previous_folder:
            self.link_unchanged()
        self.complete_samples()
        super().post_dump(*args, **kwargs)
        open(os.path.join(folder, self.MARKER), "w").close()
