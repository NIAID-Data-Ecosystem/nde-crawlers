"""Tests for utils/drive_lookups.py: converting curated sheet tabs and refreshing lookup files.

Run from the repository root: python biothings-hub/files/nde-hub/tests/test_drive_lookups.py
"""

import csv
import importlib.util
import logging
import os
import pathlib
import sys
import tempfile
import types
import unittest
from unittest import mock

HUB_DIR = pathlib.Path(__file__).resolve().parents[1]

# The module only needs `config` for its logger and two settings; the real one
# creates the hub's data folders on import.
config = types.ModuleType("config")
config.logger = logging.getLogger("test_drive_lookups")
config.GOOGLE_SERVICE_ACCOUNT_FILE = None
config.LOOKUP_SPREADSHEETS = {}
sys.modules["config"] = config

spec = importlib.util.spec_from_file_location("drive_lookups", HUB_DIR / "utils" / "drive_lookups.py")
drive_lookups = importlib.util.module_from_spec(spec)
spec.loader.exec_module(drive_lookups)

HUB_HEADER = ["Repository Technique", "Manually Mapped Term", "Ontology", "URL"]
NEW_HEADER = ["Repository", "Technique", "Manually Mapped Term", "Ontology", "URL", "record_count"]
OBI_SEQ = "http://purl.obolibrary.org/obo/OBI_0600047"


def read_csv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.reader(f))


class TechniqueRowsTest(unittest.TestCase):
    def test_generated_tab_keeps_mapped_rows_once(self):
        tab = [
            NEW_HEADER,
            [],
            ["## TOP 10 BY FREQUENCY ##"],
            ["omicsdi", "Sequencing", "sequencing assay", "OBI", OBI_SEQ, "40"],
            ["## ALL 3 ENTRIES (sorted by frequency) ##"],
            ["omicsdi", "Sequencing", "sequencing assay", "OBI", OBI_SEQ, "40"],
            ["omicsdi", "Unmapped thing", "", "", "", "3"],
            ["omicsdi", "Not available", "DELETE", "", "", "2"],
        ]
        self.assertEqual(
            drive_lookups.technique_rows([tab]),
            [HUB_HEADER, ["Sequencing", "sequencing assay", "OBI", OBI_SEQ], ["Not available", "DELETE", "", ""]],
        )

    def test_field_routing_and_url_only_rows_are_kept(self):
        tab = [
            HUB_HEADER + ["Field"],
            ["Case Set", "", "", "", "keywords"],
            ["Copy Number Variation (CNV)", "", "", "", "variableMeasured"],
            ["RNA-seq of coding RNA", "", "EFO", "http://www.ebi.ac.uk/efo/EFO_0003738", ""],
            ["Clinical Diagnostic Testing", "Clinical Diagnostic Testing", "", "", "measurementTechnique"],
            ["Case-Cohort", "", "", "", "measurementTechnique"],
        ]
        rows = drive_lookups.technique_rows([tab])
        self.assertEqual(rows[0], HUB_HEADER + ["Field"])
        self.assertEqual(
            [r[0] for r in rows[1:]],
            ["Case Set", "Copy Number Variation (CNV)", "RNA-seq of coding RNA", "Clinical Diagnostic Testing"],
        )

    def test_row_typed_one_column_left_is_skipped(self):
        tab = [
            NEW_HEADER,
            ["immport", "Multiplexed Bead Based Immunoassay", "NCIT", "http://purl.obolibrary.org/obo/NCIT_C135455"],
        ]
        with self.assertLogs(config.logger, "WARNING"):
            self.assertEqual(drive_lookups.technique_rows([tab]), [HUB_HEADER])

    def test_tabs_are_combined_and_aliases_understood(self):
        old = [
            ["Repository Technique (originalName)", "Manually Mapped Term", "Ontology", "URL", "notes"],
            ["CITESeq", "CITE-seq", "OBI", "u1", "x"],
        ]
        new = [
            NEW_HEADER,
            ["ark", "Olink Flex", "Olink assay", "OBI", "u2", "1"],
            ["ark", "CITESeq", "CITE-seq", "OBI", "u1", "4"],
        ]
        self.assertEqual(
            drive_lookups.technique_rows([old, new]),
            [HUB_HEADER, ["CITESeq", "CITE-seq", "OBI", "u1"], ["Olink Flex", "Olink assay", "OBI", "u2"]],
        )

    def test_tab_without_technique_column_is_rejected(self):
        with self.assertRaises(ValueError):
            drive_lookups.technique_rows([[["Name", "URL"], ["a", "b"]]])


class TableRowsTest(unittest.TestCase):
    def test_rows_are_fitted_to_the_header_and_blank_rows_dropped(self):
        tab = [
            ["_id", "Summary", "Processed Summary"],
            ["immport_sdy1", "s"],
            [],
            ["  "],
            ["immport_sdy2", "s", "p", "extra"],
        ]
        self.assertEqual(
            drive_lookups.table_rows([tab]),
            [["_id", "Summary", "Processed Summary"], ["immport_sdy1", "s", ""], ["immport_sdy2", "s", "p"]],
        )


class SpecTest(unittest.TestCase):
    def test_which_tabs_a_file_comes_from(self):
        self.assertEqual(drive_lookups._spec("measurement_technique", "omicsdi.csv")[0], ("omicsdi_new",))
        self.assertEqual(drive_lookups._spec("measurement_technique", "ncbi_geo.csv")[0], ("geo",))
        self.assertEqual(drive_lookups._spec("nctid", "nctid.csv")[0], None)
        self.assertEqual(drive_lookups._spec("disambiguating_description", "immport.csv")[0], ("ImmPort",))
        self.assertIsNone(drive_lookups._spec("disambiguating_description", "clinepidb.csv"))
        self.assertIsNone(drive_lookups._spec("topic_category", "omicsdi.json"))


class ReadTabsTest(unittest.TestCase):
    def session(self, titles, value_ranges):
        metadata = mock.Mock(**{"json.return_value": {"sheets": [{"properties": {"title": t}} for t in titles]}})
        values = mock.Mock(**{"json.return_value": {"valueRanges": value_ranges}})
        return mock.Mock(**{"get.side_effect": [metadata, values]})

    def test_existing_tabs_are_read_in_one_request(self):
        session = self.session(["notes", "sra", "sra_new"], [{"values": [["a"]]}, {}])
        with mock.patch.object(drive_lookups, "_session", return_value=session):
            values = drive_lookups.read_tabs("id", ("sra", "sra_clean", "sra_new"), "key.json")
        self.assertEqual(values, [[["a"]], []])
        url, kwargs = session.get.call_args.args[0], session.get.call_args.kwargs
        self.assertEqual(url, f"{drive_lookups.SHEETS_API}/id/values:batchGet")
        self.assertEqual(kwargs["params"]["ranges"], ["'sra'", "'sra_new'"])

    def test_first_tab_and_missing_tabs(self):
        session = self.session(["Sheet1", "Other"], [{"values": [["h"]]}])
        with mock.patch.object(drive_lookups, "_session", return_value=session):
            self.assertEqual(drive_lookups.read_tabs("id", None, "key.json"), [[["h"]]])
        self.assertEqual(session.get.call_args.kwargs["params"]["ranges"], ["'Sheet1'"])
        session = self.session(["Sheet1"], [])
        with mock.patch.object(drive_lookups, "_session", return_value=session):
            self.assertIsNone(drive_lookups.read_tabs("id", ("ark_new",), "key.json"))
        self.assertEqual(session.get.call_count, 1)

    def test_tab_titles_are_quoted(self):
        self.assertEqual(drive_lookups._a1("ClinEpiDB (revised)"), "'ClinEpiDB (revised)'")
        self.assertEqual(drive_lookups._a1("Dylan's tab"), "'Dylan''s tab'")


class RefreshTest(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()
        self.path = os.path.join(self.dir.name, "lincs.csv")
        patcher = mock.patch.multiple(
            config, GOOGLE_SERVICE_ACCOUNT_FILE="key.json", LOOKUP_SPREADSHEETS={"measurement_technique": "sheet-id"}
        )
        patcher.start()
        self.addCleanup(patcher.stop)
        self.addCleanup(self.dir.cleanup)

    def write_local(self, rows):
        with open(self.path, "w", newline="", encoding="utf-8") as f:
            csv.writer(f).writerows(rows)

    def refresh(self, tabs):
        with mock.patch.object(drive_lookups, "read_tabs", return_value=tabs) as read_tabs:
            drive_lookups.refresh("measurement_technique", self.path)
        return read_tabs

    def test_local_file_is_replaced_by_the_tab(self):
        self.write_local([HUB_HEADER, ["Old", "old term", "OBI", "u0"]])
        read_tabs = self.refresh([[HUB_HEADER, ["New", "new term", "OBI", "u1"]]])
        read_tabs.assert_called_once_with("sheet-id", ("lincs",), "key.json")
        self.assertEqual(read_csv(self.path), [HUB_HEADER, ["New", "new term", "OBI", "u1"]])

    def test_unchanged_file_is_not_rewritten(self):
        rows = [HUB_HEADER, ["New", "new term", "OBI", "u1"]]
        self.refresh([rows])
        os.utime(self.path, (0, 0))
        self.assertFalse(drive_lookups.write_if_changed(self.path, rows, "lincs"))
        self.refresh([rows])
        self.assertEqual(os.path.getmtime(self.path), 0)

    def test_local_file_is_kept_when_the_sheet_fails(self):
        self.write_local([HUB_HEADER, ["Old", "old term", "OBI", "u0"]])
        with mock.patch.object(drive_lookups, "read_tabs", side_effect=OSError("no network")):
            with self.assertLogs(config.logger, "WARNING"):
                drive_lookups.refresh("measurement_technique", self.path)
        self.assertEqual(read_csv(self.path)[1], ["Old", "old term", "OBI", "u0"])

    def test_local_file_is_kept_when_the_tab_is_empty_or_missing(self):
        self.write_local([HUB_HEADER, ["Old", "old term", "OBI", "u0"]])
        with self.assertLogs(config.logger, "WARNING"):
            self.refresh([[HUB_HEADER, ["Unmapped", "", "", ""]]])
        self.refresh(None)
        self.assertEqual(read_csv(self.path)[1], ["Old", "old term", "OBI", "u0"])

    def test_table_without_the_loaders_columns_is_not_used(self):
        path = os.path.join(self.dir.name, "nctid.csv")
        with mock.patch.dict(config.LOOKUP_SPREADSHEETS, {"nctid": "nct-sheet"}):
            with mock.patch.object(drive_lookups, "read_tabs", return_value=[[["studytype", "IRI"], ["A", "u"]]]):
                with self.assertLogs(config.logger, "WARNING"):
                    drive_lookups.refresh("nctid", path)
        self.assertFalse(os.path.exists(path))

    def test_command_line_shows_changes_and_writes_only_when_asked(self):
        self.write_local([HUB_HEADER, ["Old", "old term", "OBI", "u0"]])
        tabs = [[HUB_HEADER, ["New", "new term", "OBI", "u1"]]]
        with mock.patch.object(drive_lookups, "read_tabs", return_value=tabs):
            with mock.patch("sys.stdout") as stdout:
                drive_lookups.main([], files=[("measurement_technique", self.path)])
            self.assertIn("1 to add, 1 to remove", "".join(c.args[0] for c in stdout.write.call_args_list))
            self.assertEqual(read_csv(self.path)[1], ["Old", "old term", "OBI", "u0"])
            with mock.patch("sys.stdout"):
                drive_lookups.main(["--write"], files=[("measurement_technique", self.path)])
        self.assertEqual(read_csv(self.path)[1], ["New", "new term", "OBI", "u1"])

    def test_nothing_is_read_without_configuration(self):
        with mock.patch.object(config, "LOOKUP_SPREADSHEETS", {}):
            read_tabs = self.refresh([[HUB_HEADER]])
        read_tabs.assert_not_called()
        self.assertFalse(os.path.exists(self.path))


if __name__ == "__main__":
    unittest.main()
