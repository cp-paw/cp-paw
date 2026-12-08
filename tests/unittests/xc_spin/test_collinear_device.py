import os
from pathlib import Path
import subprocess
import unittest


@unittest.skipUnless(os.environ.get('CPPAW_COLLINEAR_PROBE'), 'No compiled collinear backend probe selected')
class CollinearDeviceTest(unittest.TestCase):
    def test_invalid_devices_fail_before_backend_initialization(self):
        executable = str(Path(os.environ['CPPAW_COLLINEAR_PROBE']).resolve(strict=True))
        env = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
        for functional, model, device, message in (
            ('SCAN', '', 'CUDA', 'Native SCAN does not use a Torch device'),
            ('SCAN', '', 'OTHER', 'Unknown XC device'),
            ('SKALA', 'absent.fun', 'OTHER', 'Unknown XC device')):
            with self.subTest(functional=functional, device=device):
                run = subprocess.run([executable, functional, model, 'published', 'closed', device],
                    env=env, capture_output=True, text=True, timeout=30)
                self.assertNotEqual(run.returncode, 0)
                self.assertIn(message, run.stdout+run.stderr)
