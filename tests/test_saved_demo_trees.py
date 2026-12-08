import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


script = Path(__file__).resolve().parents[1] / "scripts" / "export_saved_demo.py"
spec = importlib.util.spec_from_file_location("export_saved_demo", script)
demo = importlib.util.module_from_spec(spec)
spec.loader.exec_module(demo)


class SavedDemoTrees(unittest.TestCase):
    def setUp(self):
        self.tree = {
            "reviewed_newick": "(A,B);",
            "reviewed": "<svg></svg>",
            "unrooted_newick": "(A,B,C);",
            "unrooted": "<svg>source</svg>",
            "alignment_fasta": ">A\nAK-\n>B\n-KT\n",
            "alignment_labels": {"A": "Model A", "B": "Model B"},
        }
        self.data = {
            "rows": [{
                "panel": "PRDM1",
                "tree_group": "PRDM1",
                "tree_reviewed_newick": "(A,B);",
                "tree_source_newick": "(A,B,C);",
                "tree_review_status": "confirmed",
            }],
            "trees": {"PRDM1/PRDM1": self.tree},
        }

    def test_exports_only_the_exact_tree_and_reports_availability(self):
        with tempfile.TemporaryDirectory() as directory:
            site = Path(directory)
            self.assertEqual(demo.export_reviewed_trees(self.data, ["PRDM1", "DND1"], site), 1)
            index = json.loads((site / "saved-model-trees.json").read_text())
            self.assertEqual(index["DND1"], [])
            tree = index["PRDM1"][0]
            self.assertTrue(tree["confirmed"])
            base = site / "reports" / "PRDM1" / "models"
            self.assertEqual((base / tree["newick"]).read_text(), "(A,B);\n")
            self.assertEqual((base / tree["svg"]).read_text(), "<svg></svg>")
            self.assertEqual((base / tree["source_newick"]).read_text(), "(A,B,C);\n")
            self.assertEqual((base / tree["alignment"]).read_text(), self.tree["alignment_fasta"])
            self.assertEqual(tree["labels"], self.tree["alignment_labels"])

    def test_rejects_a_tree_from_another_review(self):
        self.tree["reviewed_newick"] = "(A,C);"
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "Tree differs from the final review"):
                demo.export_reviewed_trees(self.data, ["PRDM1"], Path(directory))

    def test_rejects_a_source_tree_for_a_different_inference(self):
        self.tree["unrooted_newick"] = "(A,C);"
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(ValueError, "Source tree differs"):
                demo.export_reviewed_trees(self.data, ["PRDM1"], Path(directory))

    def test_handoff_contains_only_final_models(self):
        models = [
            dict(panel="PRDM1", model_id="main", decision="primary_target", species="Animal A"),
            dict(panel="PRDM1", model_id="extra", decision="special_case", species="Animal B"),
            dict(panel="PRDM1", model_id="rejected", decision="excluded", species="Animal C"),
            dict(panel="PRDM1", model_id="", decision="primary_target", species="Animal D"),
        ]
        with tempfile.TemporaryDirectory() as directory:
            site = Path(directory)
            self.assertEqual(demo.export_saved_handoff(models, ["PRDM1"], site), 2)
            saved = json.loads((site / "saved-stage2-handoff.json").read_text())
            self.assertEqual([row["model_id"] for row in saved["PRDM1"]], ["main", "extra"])
