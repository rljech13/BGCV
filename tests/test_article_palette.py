import unittest
from pathlib import Path

from genecontext.article_palette import recolor_html


class ArticlePaletteTests(unittest.TestCase):
    def test_saves_interface_colors_without_changing_embedded_evidence(self):
        data = '<script type="application/json">{"stroke":"#285d89","css":"<style>.x{color:#216c69}</style>"}</script>'
        code = "<script>const stroke = '#285d89';</script>"
        html = ('<style>body{color:#233a3e}a{color:#216c69}'
                '.rose{background:#B97578}.gold{background:#C8A84C}</style>'
                '<div data-style="#216c69" style="border-color:#d8e4e1">#216c69</div>'
                + data + code)
        styled = recolor_html(html)
        self.assertIn('body{color:#253742}a{color:#7C5B85}', styled)
        self.assertIn('data-style="#216c69" style="border-color:#D2DCDD"', styled)
        self.assertIn('.rose{background:#B97578}.gold{background:#C8A84C}', styled)
        self.assertIn(data + code, styled)
        self.assertEqual(recolor_html(styled), styled)

    def test_project_shell_and_stage_templates_use_manuscript_ink(self):
        root = Path(__file__).resolve().parents[1]
        for name in (
            "portable-review/desktop.html",
            "genecontext/stage1_review.txt",
            "genecontext/stage2_review.txt",
            "genecontext/stage4_report.txt",
            "scripts/saved_reference_scores.html",
        ):
            with self.subTest(name=name):
                text = (root / name).read_text()
                self.assertIn("#253742", text)
                self.assertIn("#7C5B85", text)


if __name__ == "__main__":
    unittest.main()
