import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch

import numpy as np

from scripts.verify_data import verify
from src.utils.resource_monitor import ResourceMonitor, atomic_json


class PortabilityTests(TestCase):
    def test_atomic_json_preserves_previous_on_failure(self):
        with TemporaryDirectory() as directory:
            path=Path(directory)/'metrics.json'
            atomic_json(path,{'count':np.int64(7),'fraction':np.float64('nan')})
            self.assertEqual(json.loads(path.read_text()),{'count':7,'fraction':None})
            with self.assertRaises(TypeError):
                atomic_json(path,{'invalid':object()})
            with patch.object(Path,'replace',side_effect=PermissionError):
                with self.assertRaises(PermissionError):
                    atomic_json(path,{'new':3})
            self.assertEqual(json.loads(path.read_text())['count'],7)
            self.assertEqual(list(Path(directory).iterdir()),[path])

    def test_checkpoint_survives_pipeline_failure(self):
        with TemporaryDirectory() as directory:
            path=Path(directory)/'trace.json'
            with self.assertRaises(RuntimeError):
                with ResourceMonitor(path):
                    raise RuntimeError('synthetic pipeline error')
            state=json.loads(path.read_text())
            self.assertEqual(state['status'],'failed')
            self.assertGreater(state['peak_sampled_rss_bytes'],0)

    def test_corrupt_download_is_rejected(self):
        with TemporaryDirectory() as directory:
            path=Path(directory)/'fixture'
            path.write_bytes(b'test')
            with self.assertRaisesRegex(ValueError,'SHA-256'):
                verify(path,{'path':'fixture','sha256':'0'*64,'bytes':4})

