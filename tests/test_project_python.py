"""Queued commands must execute inside the configured clean environment."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

from genecontext.project import Project, atomic
from genecontext.project_run import queue_spec
from test_project import study


class ConfiguredPython(unittest.TestCase):
    def test_queue_keeps_venv_python_path_and_prefix(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp).resolve()
            env=root/'clean-env'
            subprocess.run([sys.executable,'-m','venv','--without-pip',str(env)],check=True)
            python=env/('Scripts/python.exe' if sys.platform=='win32' else 'bin/python')
            project=study(root)
            queue=root/'queue'
            queue.mkdir()
            atomic(queue/'state.json',dict(policy={},jobs=[]))
            project.data['execution']=dict(stage2=dict(mode='queue',root=str(queue),
                source=str(Path(__file__).resolve().parents[1]),entrypoint='not-executed',python=str(python)))
            project.path.write_text(json.dumps(project.data))
            project=Project(project.path)
            prepared=dict(target='custom',argv=[sys.executable,'-m','bgcv','prepare-models'],
                windows=dict(regions=[],source_review_id='control'),config_sha256='f'*64)
            spec=queue_spec(project,prepared)
            self.assertEqual(spec['command'][0],str(python))
            prefix=subprocess.check_output([spec['command'][0],'-I','-c','import sys;print(sys.prefix)'],text=True).strip()
            self.assertEqual(Path(prefix).resolve(),env)
