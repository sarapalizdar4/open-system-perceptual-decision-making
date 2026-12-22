"""Refine unfinished starts with a bounded 5-variable quasi-Newton search."""
from optimize import score,encode,decode,fitp,integrated,loss,minimize
from multiprocessing import Pool
import numpy as np
import json

def polish(r):
    t0=np.array(r['theta'])
    x0=encode(t0)
    # A finite difference on all five coordinates. Coordinates are log(muQ), log(DQ),
    # log(DM), muM/DM and alpha. There is no equality constraint on the mixture.
    def fg(x):
        f=score(x)
        g=np.empty(5)
        for k in range(5):
            step=2.e-6 if k<3 else 2.e-7
            if k>=3 and x[k]>.9999: step=-step
            y=x.copy(); y[k]+=step
            g[k]=(score(y)-f)/step
        return f,g
    ans=minimize(fg,x0,method='L-BFGS-B',jac=True,
                 bounds=[(-31,21)]*3+[(0,1),(0,1)],
                 options={'maxiter':55,'maxls':16,'ftol':1e-12,'gtol':3e-6})
    t=decode(ans.x)
    p=fitp(t)
    return dict(i=r['i'],start=t0.tolist(),theta=t.tolist(),p=p.tolist(),integrated=integrated(t).tolist(),
                score=loss(p),success=bool(ans.success),status=str(ans.message),nfev=ans.nfev*6)
if __name__=='__main__':
    import sys
    for name in (sys.argv[1:] or ('starts','extra')):
        records=list(map(json.loads,open(name+'.jsonl')))
        assert len(records)=={'starts':64,'extra':24}[name]
        work=sorted([r for r in records if not r['success']],key=lambda r:r['i'])
        with Pool(6) as pool,open('refine_'+name+'.jsonl','w') as f:
            for record in pool.imap_unordered(polish,work):
                print(json.dumps(record),file=f,flush=True)
