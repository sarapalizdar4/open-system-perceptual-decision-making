"""Check saved results without generating new data or fitting either model."""
import unittest
from pathlib import Path
import subprocess
import sys

STUDY=Path(__file__).resolve().parents[1]/'studies/2026-12-22_predictive-recovery'

class TestRecovery(unittest.TestCase):
    def test_artifacts(self):
        subprocess.run([sys.executable,'-B','validate.py','results'],cwd=STUDY,check=True)
        images=list((STUDY/'results').glob('*.png'))
        self.assertEqual([x.name for x in images],['Kiani_Predictive_Recovery.png'])
        self.assertTrue(images[0].read_bytes().startswith(b'\x89PNG\r\n\x1a\n'))
