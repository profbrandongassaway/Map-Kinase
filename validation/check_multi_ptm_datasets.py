"""Independent synthetic identity/ranking checks for multiple PTM datasets.

These are model checks, not claims about upload UI, rendered shapes, or layout.
The hand-authored ledger is intentionally independent of the production sorter.
"""
from copy import deepcopy
from dataclasses import FrozenInstanceError
import itertools
import json
import math
import unittest

from MapKinase_WebApp.mk_ptm_datasets import (
    initial_ptm_observations, normalize_ptm_dataset, prepare_ptm_dataset,
    ranked_ptm_inventory, select_ptm_source_rows,
)


COMPARISONS = ["C:A", "C:B"]


def fixture_datasets():
    # Source schemas and C:/O: order intentionally differ between datasets.
    return [
        {"dataset_id": "experiment-a", "name": "Phospho", "type": "Phosphorylation", "shape": "Circle",
         "headers": ["Accession", "Site", "C:B", "C:A", "O:A", "O:B", "PSP: regulatory_site", "T: Note"],
         "rows": [["P00001", "10", "1", "9", "0.1", "0.2", "", "a10"],
                  ["P00001", "30", "-3", "0.5", "0.3", "0.4", "+", "a30"],
                  ["P00001", "70", "NA", "NaN", "", "", "", "a70"],
                  ["P00002", "5", "100", "100", "", "", "+", "other protein"]]},
        {"dataset_id": "experiment-b", "name": "Ubiquitin", "type": "Ubiquitination", "shape": "Diamond",
         "headers": ["Protein", "Position", "O:B", "C:A", "O:A", "C:B", "T: Note", "PSP: regulatory_site"],
         "rows": [["P00001", "10", "0.8", "2", "0.7", "-7", "b10", ""],
                  ["P00001", "20", "0.6", "1", "0.5", "0.5", "b20", "+"],
                  ["P00001", "125;127", "", "-2", "", "1", "b-composite", ""],
                  ["P00001", "80", "", "NA", "", "NA", "b80", ""]]},
    ]


def normalize(datasets, comparisons=COMPARISONS):
    return [normalize_ptm_dataset(dataset, comparisons) for dataset in datasets]


def ledger(inventory):
    return [(observation.dataset_id, observation.site_label) for observation in inventory]


class MultiPTMDatasetRules(unittest.TestCase):
    def test_combined_order_and_single_cap_follow_hand_authored_ledger(self):
        inventory = ranked_ptm_inventory(normalize(fixture_datasets()), "P00001")
        expected = [("experiment-a", "30"), ("experiment-b", "20"),
                    ("experiment-a", "10"), ("experiment-b", "10"),
                    ("experiment-b", "125;127"), ("experiment-a", "70"),
                    ("experiment-b", "80")]
        self.assertEqual(ledger(inventory), expected)
        self.assertEqual(ledger(initial_ptm_observations(inventory, 4)), expected[:4])
        self.assertEqual(len(inventory), 7)  # The cap retains hidden observations.
        self.assertEqual(initial_ptm_observations(inventory, 0), ())
        self.assertEqual(initial_ptm_observations(inventory, 99), inventory)

    def test_same_site_keeps_values_outlines_type_tooltip_and_shape_separate(self):
        observations = [item for item in ranked_ptm_inventory(normalize(fixture_datasets()), "P00001")
                        if item.site_label == "10"]
        self.assertEqual(len({item.observation_id for item in observations}), 2)
        a, b = observations
        self.assertEqual(dict(a.measurements), {"C:A": 9, "C:B": 1})
        self.assertEqual(dict(b.measurements), {"C:A": 2, "C:B": -7})
        self.assertEqual(dict(a.outlines), {"C:A": .1, "C:B": .2})
        self.assertEqual(dict(b.outlines), {"C:A": .7, "C:B": .8})
        self.assertEqual((a.modification_type, a.shape, a.tooltip_values["T: Note"]),
                         ("phosphorylation", "Circle", "a10"))
        self.assertEqual((b.modification_type, b.shape, b.tooltip_values["T: Note"]),
                         ("ubiquitination", "Diamond", "b10"))

    def test_outline_suffix_alignment_preserves_existing_case_and_spacing_policy(self):
        dataset = {"headers": ["ID", "Site", "C: Drug  A", "O:drug a"],
                   "rows": [["P", "10", "2", "0.25"]]}
        observation = normalize_ptm_dataset(dataset, ["C: Drug  A"]).observations[0]
        self.assertEqual(observation.outlines["C: Drug  A"], .25)
        dataset["headers"].append("O: Drug A")
        dataset["rows"][0].append("0.5")
        with self.assertRaisesRegex(ValueError, "outline.*ambiguous"):
            normalize_ptm_dataset(dataset, ["C: Drug  A"])

    def test_same_site_annotations_remain_attached_to_their_dataset(self):
        sources = fixture_datasets()
        for source, mark in zip(sources, ("phospho mark", "ubiquitin mark")):
            source["headers"].append("PSP: Site Annotations")
            for row in source["rows"]:
                row.append(json.dumps([{"site_position": 10, "values": {"ON_FUNCTION": mark}}]))
        inventory = ranked_ptm_inventory(normalize(sources), "P00001")
        same_site = [item for item in inventory if item.site_label == "10"]
        self.assertEqual([item.site_annotations[0]["values"]["ON_FUNCTION"] for item in same_site],
                         ["phospho mark", "ubiquitin mark"])

    def test_dataset_and_source_row_permutations_preserve_rank_and_ids(self):
        sources = fixture_datasets()
        original = ranked_ptm_inventory(normalize(sources), "P00001")
        for order in itertools.permutations(range(2)):
            changed = [deepcopy(sources[index]) for index in order]
            for dataset in changed:
                dataset["rows"].reverse()
            actual = ranked_ptm_inventory(normalize(changed), "P00001")
            self.assertEqual([item.observation_id for item in actual], [item.observation_id for item in original])

    def test_renaming_shape_swaps_and_comparison_order_do_not_reselect(self):
        sources = fixture_datasets()
        before = ranked_ptm_inventory(normalize(sources), "P00001")
        sources[0].update(name="Z renamed", shape="Diamond", file_path="different.csv")
        sources[1].update(name="A renamed", shape="Circle")
        after = ranked_ptm_inventory(normalize(sources, list(reversed(COMPARISONS))), "P00001")
        self.assertEqual([item.observation_id for item in before], [item.observation_id for item in after])

    def test_numeric_ties_and_missing_values_have_independent_expected_order(self):
        source = {"headers": ["ID", "Site", "C:A", "C:B", "PSP: regulatory_site"],
                  "rows": [["P", "40", "-3", "NA", ""], ["P", "10", "3", "1", ""],
                           ["P", "50", "NA", "NA", "+"], ["P", "20", "NA", "NA", ""]]}
        inventory = ranked_ptm_inventory(normalize([source]), "P")
        self.assertEqual([item.site_label for item in inventory], ["50", "10", "40", "20"])
        self.assertEqual(inventory[0].selection_score, -math.inf)
        self.assertIsNone(inventory[0].measurements["C:A"])

    def test_neither_modification_has_reserved_places(self):
        for winner in (0, 1):
            sources = fixture_datasets()
            for index, source in enumerate(sources):
                headers = source["headers"]
                for row in source["rows"]:
                    row[headers.index("PSP: regulatory_site")] = ""
                    row[headers.index("C:A")] = "100" if index == winner else "1"
                    row[headers.index("C:B")] = "0"
            inventory = ranked_ptm_inventory(normalize(sources), "P00001")
            selected = initial_ptm_observations(inventory, 2)
            self.assertEqual({item.dataset_id for item in selected}, {sources[winner]["dataset_id"]})

    def test_same_modification_and_exact_duplicate_rows_are_retained(self):
        sources = fixture_datasets()
        sources[1]["type"] = "Phosphorylation"
        sources[0]["rows"].append(deepcopy(sources[0]["rows"][0]))
        inventory = ranked_ptm_inventory(normalize(sources), "P00001")
        self.assertEqual(len(inventory), 8)
        self.assertEqual(len({item.observation_id for item in inventory}), 8)
        self.assertEqual(sum(item.site_label == "10" for item in inventory), 3)

    def test_exact_scientific_ties_do_not_depend_on_dataset_order_or_name(self):
        sources = [{"dataset_id": key, "type": modification, "headers": ["ID", "Site", "C:A"],
                    "rows": [["P", "42", "2"]]} for key, modification in
                   [("z", "phosphorylation"), ("a", "ubiquitination"), ("m", "phosphorylation")]]
        expected = [item.observation_id for item in ranked_ptm_inventory(normalize(sources, ["C:A"]), "P")]
        for permutation in itertools.permutations(sources):
            changed = deepcopy(list(permutation))
            for index, source in enumerate(changed):
                source["name"] = f"Renamed {index}"
                source["shape"] = ["Square", "Circle", "Diamond"][index]
            self.assertEqual([item.observation_id for item in ranked_ptm_inventory(normalize(changed, ["C:A"]), "P")], expected)

    def test_composite_is_one_observation_and_separate_sites_stay_separate(self):
        source = {"headers": ["ID", "Site", "C:A"],
                  "rows": [["P", "125", "1"], ["P", "127", "1"], ["P", "125;127", "1"]]}
        dataset = normalize_ptm_dataset(source, ["C:A"])
        self.assertEqual([item.site_positions for item in dataset.observations], [(125,), (127,), (125, 127)])

    def test_prepared_identity_survives_filter_annotation_and_json_round_trip(self):
        prepared = prepare_ptm_dataset(fixture_datasets()[0])
        before = normalize_ptm_dataset(prepared, COMPARISONS)
        filtered = select_ptm_source_rows(prepared, [2, 0])
        filtered["headers"].append("PSP: Site Annotations")
        for row in filtered["rows"]:
            row.append(json.dumps([{"site_position": int(row[1]), "values": {"ON_FUNCTION": "test"}}]))
        after = normalize_ptm_dataset(json.loads(json.dumps(filtered)), COMPARISONS)
        self.assertEqual([item.observation_id for item in after.observations],
                         [before.observations[index].observation_id for index in (2, 0)])
        self.assertEqual([item.source_row_number for item in after.observations], [4, 2])
        self.assertEqual(after.source_revision, before.source_revision)

    def test_identical_upload_instances_require_distinct_ids_and_keep_both(self):
        source = fixture_datasets()[0]
        source.pop("dataset_id")
        a, b = prepare_ptm_dataset(source), prepare_ptm_dataset(source)
        self.assertNotEqual(a["dataset_id"], b["dataset_id"])
        datasets = normalize([a, b])
        self.assertEqual(len(ranked_ptm_inventory(datasets, "P00001")), 6)
        with self.assertRaisesRegex(ValueError, "distinct dataset IDs"):
            ranked_ptm_inventory([datasets[0], datasets[0]], "P00001")

    def test_input_and_nested_annotations_are_not_mutated_or_shared(self):
        source = fixture_datasets()[0]
        source["headers"].append("PSP: Site Annotations")
        for row in source["rows"]:
            row.append([{"site_position": 10, "values": {"ON_FUNCTION": "original"}}])
        original = deepcopy(source)
        dataset = normalize_ptm_dataset(source, COMPARISONS)
        self.assertEqual(source, original)
        observation = dataset.observations[0]
        source["rows"][0][-1][0]["values"]["ON_FUNCTION"] = "changed"
        self.assertEqual(observation.site_annotations[0]["values"]["ON_FUNCTION"], "original")
        with self.assertRaises(TypeError):
            observation.measurements["C:A"] = 99
        with self.assertRaises(TypeError):
            observation.site_annotations[0]["values"]["ON_FUNCTION"] = "changed"
        with self.assertRaises(FrozenInstanceError):
            observation.shape = "Diamond"
        payload = observation.to_dict()
        payload["site_annotations"][0]["values"]["ON_FUNCTION"] = "payload edit"
        self.assertEqual(observation.site_annotations[0]["values"]["ON_FUNCTION"], "original")

    def test_missing_and_composite_observations_export_as_strict_json(self):
        inventory = ranked_ptm_inventory(normalize(fixture_datasets()), "P00001")
        payload = [item.to_dict() for item in inventory]
        restored = json.loads(json.dumps(payload, allow_nan=False))
        self.assertEqual(restored[-1]["selection_score"], None)
        self.assertEqual(restored[4]["site_positions"], [125, 127])

    def test_canonical_and_engine_table_formats_agree(self):
        canonical = fixture_datasets()[0]
        engine = deepcopy(canonical)
        engine["data_headers"] = engine.pop("headers")
        engine["data_rows"] = engine.pop("rows")
        self.assertEqual(normalize_ptm_dataset(canonical, COMPARISONS), normalize_ptm_dataset(engine, COMPARISONS))

    def test_malformed_schema_provenance_measurements_and_caps_fail_clearly(self):
        mutations = [
            lambda source: source["headers"].append(source["headers"][0]),
            lambda source: source["rows"][0].pop(),
            lambda source: source.update(source_row_ids=["same"] * len(source["rows"])),
            lambda source: source.update(source_row_numbers=[2]),
            lambda source: source.update(shape="Triangle"),
            lambda source: source.update(type="unknown"),
            lambda source: source.update(uniprot_column="missing"),
            lambda source: source["rows"][0].__setitem__(1, "uncertain"),
        ]
        for mutate in mutations:
            with self.subTest(mutation=mutate):
                source = fixture_datasets()[0]
                mutate(source)
                with self.assertRaises(ValueError):
                    normalize_ptm_dataset(source, COMPARISONS)
        for invalid in ("inf", "-inf", "not a number"):
            source = fixture_datasets()[0]
            source["rows"][0][2] = invalid
            with self.assertRaisesRegex(ValueError, "measurement"):
                normalize_ptm_dataset(source, COMPARISONS)
        for comparisons in (["C:Missing"], ["C:A", "C:A"], []):
            with self.assertRaises(ValueError):
                normalize_ptm_dataset(fixture_datasets()[0], comparisons)
        for cap in (-1, True, 2.5):
            with self.assertRaises(ValueError):
                initial_ptm_observations((), cap)
        for indices in ([0, 0], [-1], [True], [99]):
            with self.assertRaises(ValueError):
                select_ptm_source_rows(fixture_datasets()[0], indices)


if __name__ == "__main__":
    unittest.main()
