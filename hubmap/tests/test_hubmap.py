import copy
import pathlib
import sys
import unittest
from unittest import mock

FILES_DIR = pathlib.Path(__file__).resolve().parents[1] / "files"
sys.path.insert(0, str(FILES_DIR))

import hubmap  # noqa: E402

DONOR = {
    "mapped_metadata": {
        "sex": ["Female"],
        "age_value": [30],
        "age_unit": ["years"],
        "race": ["Unknown"],
        "abo_blood_group_system": ["Blood Type O"],
    }
}
ORGANS = ["Kidney (Left)"]


def source_sample(uuid, hubmap_id, category):
    return {"uuid": uuid, "hubmap_id": hubmap_id, "entity_type": "Sample", "mapped_sample_category": category}


SECTION = source_sample("s3", "HBM333.CCCC.333", "Section")
SECTION_2 = source_sample("s4", "HBM444.DDDD.444", "Section")

# Organ -> Block -> Section -> raw Dataset -> processed Dataset, plus a dataset assayed on two sections.
DATASETS = [
    {
        "uuid": "d1",
        "hubmap_id": "HBM111.AAAA.111",
        "source_samples": [SECTION],
        "origin_samples_unique_mapped_organs": ORGANS,
        "donor": DONOR,
    },
    {
        "uuid": "d2",
        "hubmap_id": "HBM222.BBBB.222",
        "immediate_ancestors": [{"uuid": "d1", "entity_type": "Dataset"}],
        "source_samples": [SECTION],
        "origin_samples_unique_mapped_organs": ORGANS,
        "donor": DONOR,
    },
    {
        "uuid": "d3",
        "hubmap_id": "HBM555.EEEE.555",
        "source_samples": [SECTION, SECTION_2, SECTION_2],
        "origin_samples_unique_mapped_organs": ORGANS,
        "donor": DONOR,
    },
]

# Nearest first, as HuBMAP lists them.
UPSTREAM = [
    {"uuid": "s2", "entity_type": "Sample", "sample_category": "block"},
    {"uuid": "s1", "entity_type": "Sample", "sample_category": "organ"},
    {"uuid": "donor-1", "entity_type": "Donor"},
]

SAMPLES = {
    "s1": {
        "uuid": "s1",
        "hubmap_id": "HBM000.ORGN.000",
        "mapped_sample_category": "Organ",
        "description": "Left kidney",
    },
    "s2": {
        "uuid": "s2",
        "hubmap_id": "HBM999.BLCK.999",
        "mapped_sample_category": "Block",
        "description": "Block embedded in OCT.",
        "metadata": {
            "notes": "Stored at -80C",
            "storage_medium": "OCT",
            "metadata_schema_id": "abc",
            "tissue_weight_value": 62,
            "tissue_weight_unit": "mg",
            "preparation_medium": "None",
        },
    },
    "s3": {
        "uuid": "s3",
        "hubmap_id": "HBM333.CCCC.333",
        "mapped_sample_category": "Section",
        "description": "Section for imaging",
        "metadata": {
            "thickness_value": 5,
            "thickness_unit": "um",
            "storage_medium": "OCT",
            "SourceSampleType": "Slice",
            "source_lab_id": "LAB-1",
        },
        "ancestors": UPSTREAM,
    },
    "s4": {
        "uuid": "s4",
        "hubmap_id": "HBM444.DDDD.444",
        "mapped_sample_category": "Section",
        # Same text as its block, so the block's description isn't repeated.
        "description": "Block embedded in OCT",
        "ancestors": UPSTREAM,
    },
}


class HubmapSampleFlatteningTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        with mock.patch.multiple(
            hubmap,
            get_ids=lambda: DATASETS,
            get_sample_ids=lambda: list(SAMPLES),
            get_collections=lambda: {},
            get_publications=lambda: {},
            _fetch_browse_json=lambda _entity_type, uuid, timeout=20: SAMPLES[uuid],
        ):
            docs = list(hubmap.parse())
        cls.datasets = {d["name"]: d for d in docs if d["@type"] == "Dataset"}
        cls.samples = {d["name"]: d for d in docs if d["@type"] == "Sample"}

    def test_dataset_lists_and_counts_source_samples(self):
        sample = self.datasets["HBM111.AAAA.111"]["sample"]
        self.assertEqual(sample["@type"], "SampleCollection")
        self.assertEqual(sample["numberOfItems"], {"@type": "QuantitativeValue", "value": 1, "unitText": "sample"})
        self.assertEqual(
            sample["itemListElement"],
            [
                {
                    "@type": "Sample",
                    "identifier": "HBM333.CCCC.333",
                    "url": "https://portal.hubmapconsortium.org/browse/sample/s3",
                }
            ],
        )
        self.assertEqual(self.datasets["HBM555.EEEE.555"]["sample"]["numberOfItems"]["value"], 2)

    def test_processed_dataset_gets_the_raw_datasets_samples(self):
        items = self.datasets["HBM222.BBBB.222"]["sample"]["itemListElement"]
        self.assertEqual([item["identifier"] for item in items], ["HBM333.CCCC.333"])

    def test_aggregate_element_summarizes_donor_and_organ(self):
        aggregate = self.datasets["HBM111.AAAA.111"]["sample"]["aggregateElement"]
        self.assertEqual(aggregate["additionalType"], "ExperimentalRunSample")
        self.assertEqual(aggregate["sex"], "Female")
        self.assertEqual(aggregate["sampleType"], [{"@type": "DefinedTerm", "name": "Section"}])
        self.assertEqual(aggregate["anatomicalStructure"], [{"@type": "DefinedTerm", "name": "Kidney (Left)"}])
        # "Unknown" race is dropped; the blood type remains.
        self.assertEqual(aggregate["associatedPhenotype"], [{"@type": "DefinedTerm", "name": "Blood Type O"}])

    def test_only_assayed_samples_are_records(self):
        self.assertEqual(sorted(self.samples), ["HBM333.CCCC.333", "HBM444.DDDD.444"])
        self.assertEqual({s["additionalType"] for s in self.samples.values()}, {"ExperimentalRunSample"})

    def test_upstream_sample_text_is_carried_on_the_assayed_sample(self):
        self.assertEqual(
            self.samples["HBM333.CCCC.333"]["description"],
            "Section for imaging. Block: Block embedded in OCT. Block notes: Stored at -80C. Organ: Left kidney",
        )
        self.assertEqual(
            self.samples["HBM444.DDDD.444"]["description"],
            "Block embedded in OCT. Block notes: Stored at -80C. Organ: Left kidney",
        )

    def test_metadata_is_carried_with_upstream_keys_prefixed(self):
        # IDs (source_lab_id, metadata_schema_id) and placeholders ("None") are skipped, and the block's
        # storage_medium matches the section's, so only its tissue weight is added.
        self.assertEqual(
            self.samples["HBM333.CCCC.333"]["additionalProperty"],
            [
                {"@type": "PropertyValue", "propertyID": "thickness", "value": "5 um"},
                {"@type": "PropertyValue", "propertyID": "storage_medium", "value": "OCT"},
                {"@type": "PropertyValue", "propertyID": "source_sample_type", "value": "Slice"},
                {"@type": "PropertyValue", "propertyID": "block_tissue_weight", "value": "62 mg"},
            ],
        )
        self.assertEqual(
            [p["propertyID"] for p in self.samples["HBM444.DDDD.444"]["additionalProperty"]],
            ["block_storage_medium", "block_tissue_weight"],
        )

    def test_assayed_sample_is_basis_for_every_dataset_it_feeds(self):
        section = self.samples["HBM333.CCCC.333"]
        self.assertEqual(
            [(entry["@type"], entry["identifier"]) for entry in section["isBasisFor"]],
            [("Dataset", "HBM111.AAAA.111"), ("Dataset", "HBM222.BBBB.222"), ("Dataset", "HBM555.EEEE.555")],
        )

    def test_portal_lookup_matches_item_list(self):
        # The portal lists a Dataset's samples with isBasisFor.identifier:"<Dataset identifier>".
        for dataset in self.datasets.values():
            linked = {
                sample["identifier"]
                for sample in self.samples.values()
                if any(entry["identifier"] == dataset["identifier"] for entry in sample.get("isBasisFor", []))
            }
            listed = {item["identifier"] for item in dataset["sample"]["itemListElement"]}
            self.assertEqual(linked, listed, dataset["identifier"])


class HubmapAuditMappingTest(unittest.TestCase):
    RAW = {
        "uuid": "r1",
        "hubmap_id": "HBM100.RRRR.100",
        "title": "Slide-seq data from the kidney (right) of a 67-year-old white male",
        "description": "19 Slide-seq arrays of the right kidney cortex",
        "soft_assaytype": "Slide-seq",
        "dataset_type": "Slide-seq",
        "data_access_level": "protected",
        "anatomy_0": ["body"],
        "anatomy_3": ["renal column"],
        "analyte_class": "Nucleic acid + protein",
        "dbgap_study_url": "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs002249",
        "dbgap_sra_experiment_url": "https://www.ncbi.nlm.nih.gov/sra/SRX21024906",
        "contributors": [
            {"name": "Evan Macosko", "first_name": "Evan", "last_name": "Macosko", "orcid_id": "0000-0002-2794-5165"},
            {"display_name": "Fei Chen ", "first_name": "Fei", "last_name": "Chen", "orcid": "0000-0003-2308-3649"},
        ],
        "contacts": [{"name": "Evan Macosko", "first_name": "Evan", "last_name": "Macosko"}],
        "metadata": {
            "library_construction_protocols_io_doi": "10.17504/protocols.io.bpgzmjx6",
            "preparation_protocol_doi": "https://dx.doi.org/10.17504/protocols.io.bpgzmjx6",
            "section_prep_protocols_io_doi": "https://www.protocols.io/view/section-prep-abc/v1",
            "analysis_protocol_doi": "",
        },
        "immediate_descendants": [{"uuid": "p1", "entity_type": "Dataset", "hubmap_id": "HBM200.PPPP.200"}],
    }
    PROCESSED = {
        "uuid": "p1",
        "hubmap_id": "HBM200.PPPP.200",
        "title": "Slide-seq [Salmon] data from the kidney (right) of a 67-year-old white male",
        "data_types": ["salmon_rnaseq_slideseq"],
        "soft_assaytype": "salmon_rnaseq_slideseq",
        "dataset_info": "salmon_rnaseq_slideseq__r1__salmon-rnaseq",
        "data_access_level": "public",
        "immediate_ancestors": [{"uuid": "r1", "entity_type": "Dataset", "hubmap_id": "HBM100.RRRR.100"}],
    }
    SECTION = {
        "uuid": "s9",
        "hubmap_id": "HBM900.SSSS.900",
        "group_name": "University of California San Diego TMC",
        "last_modified_timestamp": 1663965044486,
        "data_access_level": "public",
        "donor": {
            "mapped_metadata": {"sex": ["Male"], "medical_history": ["Hyperlipidimia"]},
            "metadata": {
                "organ_donor_data": [
                    {
                        "grouping_concept_preferred_term": "Medical History",
                        "preferred_term": "Hyperlipidimia",
                        "code": "55822004",
                        "sab": "SNOMEDCT_US",
                    },
                    {
                        "grouping_concept_preferred_term": "Mechanism of Injury",
                        "preferred_term": "Cardiovascular",
                        "code": "405617006",
                        "sab": "SNOMEDCT_US ",
                    },
                    {"grouping_concept_preferred_term": "Race", "preferred_term": "White", "code": "413773004"},
                ]
            },
        },
        "ancestors": [{"uuid": "b9", "entity_type": "Sample"}],
    }
    BLOCK = {"uuid": "b9", "sample_category": "block", "metadata": {"procedure_date": "2019-07-01"}}

    @classmethod
    def setUpClass(cls):
        raw = dict(cls.RAW, source_samples=[{"uuid": "s9", "hubmap_id": "HBM900.SSSS.900"}])
        with mock.patch.multiple(
            hubmap,
            get_ids=lambda: [raw, cls.PROCESSED],
            get_sample_ids=lambda: ["s9"],
            get_collections=lambda: {},
            get_publications=lambda: {},
            _fetch_browse_json=lambda _entity_type, uuid, timeout=20: {"s9": cls.SECTION, "b9": cls.BLOCK}[uuid],
        ):
            docs = list(hubmap.parse())
        cls.raw, cls.processed, cls.sample = docs

    def test_title_is_the_name_and_the_labs_description_the_description(self):
        self.assertEqual(self.raw["name"], self.RAW["title"])
        self.assertEqual(self.raw["identifier"], "HBM100.RRRR.100")
        self.assertEqual(self.raw["description"], "19 Slide-seq arrays of the right kidney cortex")
        self.assertEqual(self.processed["description"], self.PROCESSED["title"])

    def test_measurement_technique_uses_the_assay_type_code(self):
        self.assertEqual(self.raw["measurementTechnique"], {"@type": "DefinedTerm", "name": "Slide-seq"})
        # Legacy data_types win, and the pipeline run id is no longer a description.
        self.assertEqual(
            self.processed["measurementTechnique"], {"@type": "DefinedTerm", "name": "salmon_rnaseq_slideseq"}
        )

    def test_authors_are_deduplicated_and_keep_current_orcids(self):
        self.assertEqual([a["name"] for a in self.raw["author"]], ["Evan Macosko", "Fei Chen"])
        self.assertEqual(self.raw["author"][1]["identifier"], "0000-0003-2308-3649")
        self.assertEqual(self.raw["author"][1]["url"], "https://orcid.org/0000-0003-2308-3649")

    def test_protocols_and_parent_dataset_are_is_based_on(self):
        self.assertEqual(
            [(w["name"], w.get("doi"), w["url"]) for w in self.raw["isBasedOn"]],
            [
                (
                    "Library construction protocol",
                    "10.17504/protocols.io.bpgzmjx6",
                    "https://doi.org/10.17504/protocols.io.bpgzmjx6",
                ),
                ("Section prep protocol", None, "https://www.protocols.io/view/section-prep-abc/v1"),
            ],
        )
        self.assertEqual(
            self.processed["isBasedOn"],
            [
                {
                    "@type": "CreativeWork",
                    "identifier": "HBM100.RRRR.100",
                    "url": "https://portal.hubmapconsortium.org/browse/dataset/r1",
                    "name": self.RAW["title"],
                }
            ],
        )
        self.assertEqual([w["identifier"] for w in self.raw["isBasisFor"]], ["HBM200.PPPP.200"])

    def test_access_license_funding_analytes_and_keywords(self):
        self.assertEqual(self.raw["conditionsOfAccess"], "Restricted")
        self.assertEqual(self.processed["conditionsOfAccess"], "Open")
        self.assertEqual(self.raw["license"], "https://creativecommons.org/licenses/by/4.0/")
        self.assertEqual(self.raw["funding"][0]["funder"]["name"], "NIH Common Fund")
        self.assertEqual([v["name"] for v in self.raw["variableMeasured"]], ["Nucleic acid", "Protein"])
        self.assertEqual(self.raw["keywords"], ["body", "renal column"])
        self.assertEqual(self.raw["usageInfo"]["name"], "dbGaP study phs002249")
        self.assertEqual(self.raw["isRelatedTo"][0]["identifier"], "SRX21024906")

    def test_sample_gets_lab_author_dates_access_species_and_coded_conditions(self):
        self.assertEqual(
            self.sample["author"], [{"@type": "Organization", "name": "University of California San Diego TMC"}]
        )
        self.assertEqual(self.sample["dateModified"], "2022-09-23")
        self.assertEqual(self.sample["dateCollected"], "2019-07-01")
        self.assertEqual(self.sample["conditionsOfAccess"], "Open")
        self.assertEqual(self.sample["species"]["name"], "Homo sapiens")
        # A mechanism of injury is MONDO's injury, with the mechanism as its originalName.
        self.assertEqual(
            [
                (c["name"], c.get("identifier"), c.get("url"), c.get("originalName"))
                for c in self.sample["healthCondition"]
            ],
            [
                ("Hyperlipidimia", "55822004", "http://snomed.info/id/55822004", None),
                ("injury", "MONDO:0021178", "http://purl.obolibrary.org/obo/MONDO_0021178", "Cardiovascular"),
            ],
        )
        # The Dataset it was assayed for is named by its title.
        self.assertEqual(self.sample["isBasisFor"][0]["name"], self.RAW["title"])


class HubmapAntibodyPanelTest(unittest.TestCase):
    # Rows as labs fill in their antibodies files.
    PANEL = [
        # The lab's antibody name, without "anti-" or "antibody".
        {"antibody_name": "Anti-CD4 antibody", "channel_id": "", "uniprot_accession_number": "P01730"},
        {"antibody_name": "CD8aantibody", "uniprot_accession_number": "P01732"},
        # A channel that names the target.
        {
            "antibody_name": None,
            "channel_id": "Keratin-14",
            "hgnc_symbol": "HGNC:6416",
            "uniprot_accession_number": "P02533",
        },
        # Dyes and channel numbers give way to the gene symbol, or else the accession.
        {"channel_id": "9_Cy3", "hgnc_symbol": "ACTA2", "uniprot_accession_number": "P62736"},
        {"channel_id": "Cy3 (mouse)", "hgnc_symbol": "TUBB3", "uniprot_accession_number": "Q9ERD7"},
        {"channel_id": "Channel:0:1", "hgnc_symbol": "HGNC:8759", "uniprot_accession_number": "P20941"},
        {"channel_id": "C12", "hgnc_symbol": "HGNC:1675, HGNC:1673", "uniprot_accession_number": "P09693, P04234"},
        # No accession, or a misspelled one: named, but not linked to UniProt.
        {"channel_id": "AF488", "hgnc_symbol": "PECAM1", "uniprot_accession_number": "N/A"},
        {"channel_id": "", "hgnc_symbol": "CD71", "uniprot_accession_number": "PO2786"},
        # Placeholder rows and stains are skipped.
        {"channel_id": "NA", "hgnc_symbol": "NA", "uniprot_accession_number": "NA"},
        {"channel_id": "Channel:0:8", "hgnc_symbol": "N/A", "uniprot_accession_number": "#NA"},
        {"channel_id": "", "hgnc_symbol": "Biotin", "uniprot_accession_number": ""},
        {"channel_id": "", "hgnc_symbol": "WGA", "uniprot_accession_number": "P10968"},
    ]

    def test_targets_are_named_and_well_formed_accessions_linked(self):
        response = mock.Mock(**{"json.return_value": {"antibodies": self.PANEL}})
        with mock.patch.object(hubmap.requests, "get", return_value=response):
            variables = hubmap._antibody_variables("d1")
        self.assertEqual(
            [(v["name"], v.get("identifier")) for v in variables],
            [
                ("CD4 protein abundance", "P01730"),
                ("CD8a protein abundance", "P01732"),
                ("Keratin-14 protein abundance", "P02533"),
                ("ACTA2 protein abundance", "P62736"),
                ("TUBB3 protein abundance", "Q9ERD7"),
                ("P20941 protein abundance", "P20941"),
                ("P09693 protein abundance", "P09693"),
                ("PECAM1 protein abundance", None),
                ("CD71 protein abundance", None),
            ],
        )
        self.assertEqual(
            variables[0],
            {
                "@type": "DefinedTerm",
                "name": "CD4 protein abundance",
                "identifier": "P01730",
                "inDefinedTermSet": "UniProt",
                "url": "https://www.uniprot.org/uniprotkb/P01730",
            },
        )
        self.assertEqual(variables[-1], {"@type": "DefinedTerm", "name": "CD71 protein abundance"})

    def test_only_protein_datasets_fetch_their_panel(self):
        # Autofluorescence datasets have an antibodies file too, of placeholder rows.
        datasets = [
            {
                "uuid": uuid,
                "hubmap_id": hubmap_id,
                "analyte_class": analyte_class,
                "metadata": {"antibodies_path": "extras/antibodies.tsv"},
            }
            for uuid, hubmap_id, analyte_class in [
                ("af1", "HBM300.AFAF.300", "Endogenous fluorophore"),
                ("m1", "HBM400.MIBI.400", "Protein"),
                ("l1", "HBM500.LGHT.500", "Nucleic acid + protein"),
            ]
        ]
        cd4 = {"@type": "DefinedTerm", "name": "CD4 protein abundance"}
        with mock.patch.object(hubmap, "_antibody_variables", return_value=[cd4]) as fetch:
            docs = {doc["identifier"]: doc for doc in hubmap.parse_datasets(datasets)}
        self.assertEqual([call.args for call in fetch.call_args_list], [("m1",), ("l1",)])
        self.assertEqual([v["name"] for v in docs["HBM300.AFAF.300"]["variableMeasured"]], ["Endogenous fluorophore"])
        self.assertEqual(
            [v["name"] for v in docs["HBM400.MIBI.400"]["variableMeasured"]], ["Protein", "CD4 protein abundance"]
        )


class HubmapSearchPagingTest(unittest.TestCase):
    def test_pages_past_the_first_response_with_search_after(self):
        pages = [["a", "b"], ["c", "d"], ["e"]]
        payloads = []

        def fake_post(url, json, timeout):
            payloads.append(copy.deepcopy(json))
            hits = [{"_id": uuid, "sort": [uuid]} for uuid in pages[len(payloads) - 1]]
            return mock.Mock(**{"json.return_value": {"hits": {"hits": hits}}})

        with mock.patch.object(hubmap.requests, "post", side_effect=fake_post):
            ids = hubmap._search_entity_ids("Sample", page_size=2)

        self.assertEqual(ids, ["a", "b", "c", "d", "e"])
        self.assertEqual([payload.get("search_after") for payload in payloads], [None, ["b"], ["d"]])


if __name__ == "__main__":
    unittest.main()
