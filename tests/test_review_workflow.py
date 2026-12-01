import json
from pathlib import Path
from subprocess import CompletedProcess
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from genecontext.review_workflow import editor_page, serve


class ReviewWorkflowTest(unittest.TestCase):
    def test_saved_app_is_adapted_without_changing_its_embedded_inputs(self):
        dataset = '<script id="interactiveReviewData" type="application/json">{"review_id":"unchanged"}</script>'
        original = (
            "<html><head></head><body>" + dataset
            + '<script type="application/x-gcf-review-script">// gcf-stop4-handoff-v1\nold();</script>'
            + '<script id="gcfReviewStorageLoader">load();</script></body></html>'
        )
        adapted = editor_page(original)
        self.assertIn(dataset, adapted)
        self.assertIn("Open updated Stage 3", adapted)
        self.assertNotIn("old();", adapted)
        self.assertLess(adapted.index("// gcf-stage4-navigation-v1"), adapted.index('id="gcfReviewStorageLoader"'))
        self.assertEqual(adapted, editor_page(adapted))

    def test_static_dossier_is_not_treated_as_an_editable_session(self):
        with self.assertRaisesRegex(ValueError, "alignment-first"):
            editor_page("<html><head></head><body>Standalone Stage 4</body></html>")

    def test_saved_workflow_passes_current_report_flags_to_launcher(self):
        with tempfile.TemporaryDirectory() as folder:
            app = Path(folder)
            (app / "review_data.json").write_text(json.dumps({"workflow": "gcf_alignment_first_v1"}))
            (app / "report.html").write_text("saved review")
            structures = app / "structures.json"
            structures.write_text("{}")
            helper = app / "review-test"
            args = SimpleNamespace(app=str(app), structures=str(structures), no_browser=True)
            help_result = CompletedProcess([], 0, stdout="", stderr="-report-python string\n-report-structures string")
            with patch("genecontext.review_workflow.helper_path", return_value=helper), \
                    patch("genecontext.review_workflow.editor_page", return_value="editor"), \
                    patch("genecontext.review_workflow.subprocess.run", return_value=help_result), \
                    patch("genecontext.review_workflow.subprocess.call", return_value=0) as launch:
                self.assertEqual(serve(args), 0)
            command = launch.call_args.args[0]
            self.assertIn("-report-python", command)
            self.assertEqual(command[command.index("-report-structures") + 1], str(structures.resolve()))
            self.assertIn("-no-browser", command)
            self.assertNotIn("-stage4-python", command)


if __name__ == "__main__":
    unittest.main()
