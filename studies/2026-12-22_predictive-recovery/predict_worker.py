"""Run one archived forward model. The only parameter input is the frozen selection."""
from pathlib import Path
import numpy as np
import json,sys,traceback

def predict(m,orders,records):
    if m=='BASE':
        import transfer
        transfer.init()
        assert orders==[[3.2,6.4],[6.4,3.2],[3.2,12.8],[12.8,3.2],[6.4,12.8],[12.8,6.4]]
    else:
        assert m=='Markov'
        from model import W,P0,T,generator,expm
        assert T==0.120
    results=[]
    for j,w in enumerate(records):
        if w is None:
            results.append(dict(p=None,error='Missing estimate'))
            continue
        try:
            if m=='BASE':
                seq=transfer.propagate(dict(w,id=j))
                p=list(seq[1:7])
                error=seq[-1]
            else:
                levels=[3.2,6.4,12.8]
                matrices={c:expm(T*generator(c,*w['theta'])) for c in levels}
                states={c:matrices[c]@P0 for c in levels}
                error=max(abs(W@states[c]-w['p'][i]) for i,c in enumerate(levels))
                p=[W@(matrices[b]@states[a]) for a,b in orders]
            assert len(p)==6 and all(0<=v<=1 for v in p) and error<1e-10
            results.append(dict(p=p,first_pulse_error=error,error=None))
        except Exception:
            results.append(dict(p=None,error=traceback.format_exc()))
    return results

if __name__=='__main__':
    data=json.loads(Path('estimates.json').read_text())
    res=predict(**data)
    with Path('outputs.json').open('x') as stream:json.dump(res,stream,allow_nan=False)
