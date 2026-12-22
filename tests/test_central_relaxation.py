"""Recheck the single-study release without refitting any data."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
STUDY=ROOT/'studies'/'2026-12-22_central-relaxation'

class CentralRelaxationTests(unittest.TestCase):
    def test_sources_and_freeze(self):
        subprocess.run([sys.executable,'-c',"""
import json
from pathlib import Path
from prepare import inputs
from test_freeze import verify
from compare import extract
f=verify()
assert inputs()==json.loads(Path('single_inputs.json').read_text())
assert json.loads(json.dumps(extract()))==json.loads(Path('benchmarks.json').read_text())
assert f['params']==[2.904880308391957,2.904880308391957,12.19855496987707]
assert f['tied_converged']==67 and f['raw_rank']==3
"""],cwd=STUDY,check=True)
    def test_markov_and_order_propagation(self):
        subprocess.run([sys.executable,'-c',"""
from pathlib import Path
from tempfile import TemporaryDirectory
from replay import replay
with TemporaryDirectory() as d:
    replay(Path(d),render=False)
"""],cwd=STUDY,check=True)
    def test_benchmarks_and_metrics(self):
        out=STUDY/'results'
        with (out/'metrics.csv').open() as fp:
            r=list(csv.DictReader(fp))
        self.assertEqual([a['model'] for a in r],['Markov','BASE','C00327_exploratory'])
        for a,b in zip(r,[11.152700888050212,4.368178305029539,2.109930134938045],strict=True):
            self.assertAlmostEqual(float(a['double_RMSE_pp']),b,places=9)
        v=json.loads((out/'markov_prediction.json').read_text())
        self.assertTrue(all(x['final_population_L1']>0 for x in v['checks']['pairs']))
        self.assertEqual(v['fit_sha256'],'1b97104db7790401562e6b841fb7f39971a2fcc0b5ad602650c98b347a9e75f5')
