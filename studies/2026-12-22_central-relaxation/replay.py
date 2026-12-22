"""Reproduce the fixed comparator, without running a new optimization or changing any archive."""
import csv, json, tempfile
from pathlib import Path
import numpy as np
from compare import compare
from model import HERE, digest
from test_freeze import verify
from validate import validate

def replay(dest, render=True):
    verify()
    source=HERE/'results'
    compare(dest)
    for name in ('orders.csv','singles.csv','recency.csv','metrics.csv'):
        with (source/name).open() as fo,(dest/name).open() as fn:
            for a,b in zip(csv.reader(fo),csv.reader(fn),strict=True):
                for v,w in zip(a,b,strict=True):
                    if v!=w:
                        np.testing.assert_allclose(float(v),float(w),rtol=0,atol=1e-10)
    stored=json.loads((source/'markov_prediction.json').read_text())
    actual=json.loads((dest/'markov_prediction.json').read_text())
    assert actual['fit_sha256']==stored['fit_sha256']==digest(source/'frozen.json')
    assert actual['orders']==stored['orders']
    np.testing.assert_allclose(stored['accuracy_pct'],actual['accuracy_pct'],atol=1e-10,rtol=0)
    if render:
        from plot import figures
        figures(dest,dest)
    print(validate())

if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        replay(Path(tmp))
    print('Freeze, predictions, order effects, fit metrics and figures verified.')
