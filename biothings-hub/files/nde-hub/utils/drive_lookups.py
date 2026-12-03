"""Refresh curated lookup files from the Google Sheets they are curated in.

The measurementTechnique, nctid and disambiguatingDescription stages read lookup
files from the hub's data folder (each stage's `lookup_file`). The files are
curated in Google Sheets, so instead of being downloaded and copied over by hand,
each upload reads the source's tabs through the Sheets API, converts them to the
file the stage reads and replaces the local copy when it changed. The local copy
is also the fallback: when a sheet can't be read (no credentials, network, API
error) or would give an empty table, the stage runs on the last copy.

Which sheet a stage reads is set in `config_local.py`, not here: the repository
is public and some of the sheets are shared by link. Without both settings no
sheet is read and every stage uses its local file, as before::

    GOOGLE_SERVICE_ACCOUNT_FILE = "/opt/home/nde/.config/nde-hub/nde-sheets-key.json"
    LOOKUP_SPREADSHEETS = {
        "measurement_technique": "<id of 'mt mappings'>",
        "nctid": "<id of 'NCT combo mappings'>",
        "disambiguating_description": "<id of 'GPT Summary Generation'>",
    }

The service account needs Viewer access to each spreadsheet, and its Google
Cloud project needs the Sheets API enabled.
"""

import csv
import io
import os
from collections import Counter
from functools import cache

import config
from config import logger

SHEETS_API = "https://sheets.googleapis.com/v4/spreadsheets"
SCOPES = ("https://www.googleapis.com/auth/spreadsheets.readonly",)

# measurementTechnique tabs of "mt mappings" for the sources whose mappings are
# not in the generated "<source>_new" tab. Several tabs are read as one table.
MEASUREMENT_TECHNIQUE_TABS = {
    "ark": ("ark", "ark_new"),
    "clinepidb": ("clinepidb",),
    "covid_radx": ("radx",),
    "dash": ("dash",),
    "dbgap": ("dbgap",),
    "lincs": ("lincs",),
    "ncbi_geo": ("geo",),
    # sra_new is the draft sra_clean was cleaned from.
    "ncbi_sra": ("sra", "sra_clean"),
    "reframedb": ("reframedb", "reframedb_new"),
}
TECHNIQUE_COLUMNS = ("Repository Technique", "Manually Mapped Term", "Ontology", "URL")
# The tabs name the repository technique column in three ways.
TECHNIQUE_ALIASES = {"Technique": "Repository Technique", "Repository Technique (originalName)": "Repository Technique"}
# The fields measurement_technique.py routes a technique to.
TECHNIQUE_FIELDS = ("measurementTechnique", "keywords", "variableMeasured")

# disambiguatingDescription summaries curated in a sheet. The others (ClinEpiDB)
# only exist as local files.
DISAMBIGUATING_DESCRIPTION_TABS = {"immport": ("ImmPort",)}

# Columns a stage's loader reads; a sheet without them is not used.
REQUIRED_COLUMNS = {
    "nctid": ("studytype", "studymodel", "designmodel", "designmethod", "IRI", "IRI.1", "IRI.2"),
    "disambiguating_description": ("_id", "Processed Summary"),
}


def technique_rows(tabs):
    """Measurement technique mappings in the hub's columns, from one or more tabs.

    The tabs come in two layouts: the hub's own columns, and the generated
    "<source>_new" tabs (Repository, Technique, ...), which also list the
    techniques nobody has mapped yet and repeat the most frequent ones under a
    "## TOP 10 ##" heading. A row is kept when it maps its technique to a term,
    a URL or DELETE, or routes it to another field (`Field` keywords or
    variableMeasured, which takes the technique as it is). Headings, unmapped
    rows and exact duplicates are dropped, and so are rows typed one column to
    the left (a URL under Ontology), which would become a term named after the
    ontology. `Field` is kept when a tab has it.
    """
    columns = list(TECHNIQUE_COLUMNS)
    rows, seen = [], set()
    for values in tabs:
        if not values:
            continue
        header = [TECHNIQUE_ALIASES.get(h.strip(), h.strip()) for h in values[0]]
        if "Repository Technique" not in header:
            raise ValueError(f"no Repository Technique column in a tab with header {values[0]}")
        if "Field" in header and "Field" not in columns:
            columns.append("Field")
        for values_row in values[1:]:
            row = dict(zip(header, (cell.strip() for cell in values_row)))
            technique = row.get("Repository Technique", "")
            if not technique or technique.startswith("#") or row.get("Repository", "").startswith("#"):
                continue
            field = row.get("Field", "")
            if not (row.get("Manually Mapped Term") or row.get("URL") or field not in ("", "measurementTechnique")):
                continue
            if row.get("Ontology", "").startswith("http") and not row.get("URL"):
                logger.warning("Lookup sync: skipped %r, its URL is in the Ontology column", technique)
                continue
            if field and field not in TECHNIQUE_FIELDS:
                logger.warning("Lookup sync: %r goes to an unknown field %r", technique, field)
            rows.append(row)
    table = [columns]
    for row in rows:
        out = tuple(row.get(column, "") for column in columns)
        if out not in seen:
            seen.add(out)
            table.append(list(out))
    return table


def table_rows(tabs):
    """The first tab as it is: its header and every non-blank row, cut or padded to the header's width."""
    values = tabs[0]
    if not values:
        return []
    width = len(values[0])
    return [list(values[0])] + [(list(r) + [""] * width)[:width] for r in values[1:] if any(c.strip() for c in r)]


def _spec(stage, filename):
    """(tabs, converter) for a stage's lookup file, or None when it isn't curated in a sheet.

    `tabs` None means the spreadsheet's first tab.
    """
    stem, ext = os.path.splitext(filename)
    if stage == "measurement_technique" and ext == ".csv":
        return MEASUREMENT_TECHNIQUE_TABS.get(stem, (f"{stem}_new",)), technique_rows
    if stage == "nctid" and filename == "nctid.csv":
        return None, table_rows
    if stage == "disambiguating_description" and stem in DISAMBIGUATING_DESCRIPTION_TABS:
        return DISAMBIGUATING_DESCRIPTION_TABS[stem], table_rows
    return None


@cache
def _session(key_file):
    from google.auth.transport.requests import AuthorizedSession
    from google.oauth2 import service_account

    credentials = service_account.Credentials.from_service_account_file(key_file, scopes=SCOPES)
    return AuthorizedSession(credentials)


def _a1(title):
    """A whole tab as an A1 range."""
    return "'" + title.replace("'", "''") + "'"


def read_tabs(spreadsheet_id, tabs, key_file):
    """The cell values of the `tabs` that exist (the first tab when `tabs` is None), or None if none does."""
    session = _session(key_file)
    url = f"{SHEETS_API}/{spreadsheet_id}"
    response = session.get(url, params={"fields": "sheets.properties.title"}, timeout=60)
    response.raise_for_status()
    titles = [sheet["properties"]["title"] for sheet in response.json().get("sheets", [])]
    wanted = titles[:1] if tabs is None else [tab for tab in tabs if tab in titles]
    if not wanted:
        return None
    response = session.get(
        f"{url}/values:batchGet",
        params={"ranges": [_a1(tab) for tab in wanted], "valueRenderOption": "FORMATTED_VALUE"},
        timeout=120,
    )
    response.raise_for_status()
    return [value_range.get("values", []) for value_range in response.json().get("valueRanges", [])]


def _csv_text(rows):
    buffer = io.StringIO()
    csv.writer(buffer, lineterminator="\n").writerows(rows)
    return buffer.getvalue()


def _data_rows(text):
    return Counter(tuple(cell.strip() for cell in row) for row in list(csv.reader(io.StringIO(text)))[1:])


def write_if_changed(path, rows, label):
    """Replace `path` with `rows` as CSV when they differ from it. Returns True if it was replaced."""
    text = _csv_text(rows)
    try:
        with open(path, encoding="utf-8", newline="") as f:
            old = f.read()
    except FileNotFoundError:
        old = None
    if text == old:
        return False
    if old is not None and len(rows) < 2 and len(_data_rows(old)):
        raise ValueError("the sheet gives an empty table")
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8", newline="") as f:
        f.write(text)
    # Atomic, so an upload running in another worker reads the old file or the new one, never half of it.
    os.replace(tmp, path)
    new_rows, old_rows = _data_rows(text), _data_rows(old or "")
    logger.info(
        "Lookup sync: %s updated from its sheet: %s rows (%s added, %s removed)",
        label,
        len(rows) - 1,
        sum((new_rows - old_rows).values()),
        sum((old_rows - new_rows).values()),
    )
    return True


def sheet_rows(stage, path):
    """The table the sheet gives for one of `stage`'s lookup files, or None when no sheet has it.

    Raises when the sheet can't be read or lacks the columns the stage reads.
    """
    spreadsheet_id = (getattr(config, "LOOKUP_SPREADSHEETS", None) or {}).get(stage)
    key_file = getattr(config, "GOOGLE_SERVICE_ACCOUNT_FILE", None)
    spec = _spec(stage, os.path.basename(path))
    if not (spreadsheet_id and key_file and spec):
        return None
    tabs, convert = spec
    values = read_tabs(spreadsheet_id, tabs, key_file)
    if values is None:
        return None
    rows = convert(values)
    missing = [c for c in REQUIRED_COLUMNS.get(stage, ()) if c not in (rows[0] if rows else [])]
    if missing:
        raise ValueError(f"the sheet has no {missing} column")
    return rows


def refresh(stage, path):
    """Bring `path`, one of `stage`'s lookup files, up to date with its sheet. Never raises."""
    label = f"{stage} {os.path.basename(path)}"
    try:
        rows = sheet_rows(stage, path)
        if rows is not None:
            write_if_changed(path, rows, label)
    except Exception as e:
        logger.warning("Lookup sync: kept the local %s, its sheet could not be used: %s", label, e)


def lookup_files():
    """(stage, local path) of every lookup file a sheet may provide, for the command line."""
    from .disambiguating_description import lookup_file as description_file
    from .measurement_technique import LOOKUP_DIR
    from .nctid import CSV_FILE

    names = set(MEASUREMENT_TECHNIQUE_TABS)
    if os.path.isdir(LOOKUP_DIR):
        names |= {name[: -len(".csv")] for name in os.listdir(LOOKUP_DIR) if name.endswith(".csv")}
    return (
        [("nctid", CSV_FILE)]
        + [("measurement_technique", os.path.join(LOOKUP_DIR, f"{name}.csv")) for name in sorted(names)]
        + [("disambiguating_description", description_file(source)) for source in DISAMBIGUATING_DESCRIPTION_TABS]
    )


def main(argv=None, files=None):
    """Show how each lookup file differs from its sheet; with --write, update the files.

    Run from the hub's directory with the hub's Python: python -m utils.drive_lookups [--write]
    """
    import argparse

    parser = argparse.ArgumentParser(description=main.__doc__.splitlines()[0])
    parser.add_argument("--write", action="store_true", help="replace the local files that differ")
    parser.add_argument("--rows", type=int, default=20, help="differing rows to print per file")
    args = parser.parse_args(argv)
    for stage, path in files or lookup_files():
        label = f"{stage} {os.path.basename(path)}"
        try:
            rows = sheet_rows(stage, path)
        except Exception as e:
            print(f"{label}: sheet not usable ({e}); the local file stays")
            continue
        if rows is None:
            print(f"{label}: no sheet tab; the local file stays")
            continue
        try:
            with open(path, encoding="utf-8", newline="") as f:
                local = _data_rows(f.read())
        except FileNotFoundError:
            local = Counter()
        sheet = _data_rows(_csv_text(rows))
        added, removed = sheet - local, local - sheet
        print(f"{label}: {len(rows) - 1} rows in the sheet, {sum(local.values())} local; ", end="")
        print(f"{sum(added.values())} to add, {sum(removed.values())} to remove")
        for sign, changed in (("-", removed), ("+", added)):
            for row in list(changed)[: args.rows]:
                print(f"    {sign} {list(row)}")
        if args.write:
            try:
                write_if_changed(path, rows, label)
            except ValueError as e:
                print(f"    not written: {e}")


if __name__ == "__main__":
    main()
