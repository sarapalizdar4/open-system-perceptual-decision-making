"""Verify the fixed design and selected single-only solution without fitting."""
import json
from pathlib import Path
import numpy as np
from model import HERE, T, R, W, X, P0, digest, generator, jacobian, score, singles

def verify(here=HERE):
    out=here/'results'
    manifest=json.loads((out/'freeze_manifest.json').read_text())
    for name,h in manifest.items():
        p=(out if name in ('frozen.json','search.json') else here)/name
        if digest(p)!=h:raise RuntimeError('Freeze hash mismatch for '+name)
    rows=json.loads((out/'search.json').read_text())
    f=json.loads((out/'frozen.json').read_text())
    best=min(r['score'] for r in rows)
    tied=[r for r in rows if r['success'] and r['score']-best<=1e-7]
    assert len({r['i'] for r in rows})==88
    assert min(tied,key=lambda r:(r['stage']=='refine',r['i']))==f['selected']
    t=f['params']
    assert t==f['selected']['params']
    assert 0<=t[0]<=t[1] and 0<=T*t[2]<=5
    assert np.isclose(W@P0,.5) and np.isclose(P0.sum(),1)
    np.testing.assert_array_equal(R.T@X,-X)
    c=f['coherence_pct']
    for v in c:
        a=generator(v,*t)
        np.testing.assert_allclose(a.sum(0),0,atol=1e-12)
        assert np.min(a-np.diag(np.diag(a)))>=0
    p=singles(c,t)
    np.testing.assert_allclose(p,f['fitted'],rtol=0,atol=1e-12)
    assert abs(score(np.array(f['observed']),p)-f['scaled_KL'])<1e-9
    np.testing.assert_allclose(jacobian(c,t),f['jacobian_raw'],rtol=0,atol=1e-12)
    return f

if __name__=='__main__':
    print('Single-pulse freeze verified',verify()['params'])
