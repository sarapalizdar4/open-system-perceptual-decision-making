"""Choose by single-pulse deviance alone. No truth, conditional profiles or double data."""
from polish import get_best
import json,numpy as np, hashlib,os
from pathlib import Path
def records(name):
    with open(name+'.jsonl') as f:return {r['id']:r['fits'] for r in map(json.loads,f)}
def freeze():
    A=records('multistart');B=records('polished')
    assert set(A)==set(B)==set(range(512))
    L=[]
    for i in range(len(A)):
        F=A[i]+B[i]
        win=get_best(F)
        assert np.isfinite(win['D']) and win['D']<1e6
        L.append(dict(id=i,**win,fit_index=F.index(win)))
    raw=json.dumps(L,separators=(',',':'),allow_nan=False).encode()
    with open('frozen.json','xb') as f:f.write(raw)
    with open('frozen.sha256','x') as f:
        for name in ['frozen.json','datasets.json','generators.json','multistart.jsonl','polished.jsonl','controls.jsonl']:
            print(hashlib.sha256(Path(name).read_bytes()).hexdigest(),name,sep='  ',file=f)
            os.chmod(name,0o444)
    os.chmod('frozen.sha256',0o444)
    print(len(L),hashlib.sha256(raw).hexdigest())
if __name__=='__main__':freeze()
