"""Generate independent binomial sufficient statistics. Truth kept out of start selection."""
import numpy as np,json
from pathlib import Path
if __name__=='__main__':
    G=json.loads(Path('generators.json').read_text())
    out=[]
    for rep in range(64):
        for i,k in enumerate(['BASE','C00327','LOW','HIGH']):
            for n in (350,3500):
                rng=np.random.default_rng([954082,n,i,rep])
                hits=rng.binomial(n,G[k]['p'])
                out.append(dict(id=len(out),generator=k,n=n,rep=rep,hits=hits.tolist()))
    Path('datasets.json').write_text(json.dumps(out,indent=1))
