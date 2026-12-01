import unittest

from genecontext.review_workflow import editor_page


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


if __name__ == "__main__":
    unittest.main()
