"""Specialized lazy imports must not shadow the original search command."""
import unittest
from unittest.mock import patch
from genecontext.cli import main


class CommandDispatch(unittest.TestCase):
    def test_original_run_reaches_the_pipeline_handler(self):
        with patch('genecontext.cli.run', return_value=0) as pipeline:
            result = main(['quick-run', '--query', 'control.faa', '--query-type', 'protein',
                           '--genomes', 'genomes.tsv', '--out', 'output'])
        self.assertEqual(result, 0)
        self.assertEqual(pipeline.call_count, 1)
        self.assertEqual(pipeline.call_args.args[0].command, 'run')


if __name__ == '__main__':
    unittest.main()
