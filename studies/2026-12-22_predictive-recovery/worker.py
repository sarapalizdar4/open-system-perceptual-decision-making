"""Isolated subprocess. Only training counts and the chosen estimator's sources are staged."""
import json, sys, time, traceback
from multiprocessing import Pool
from pathlib import Path
import numpy as np

MODEL=sys.argv[1]
if MODEL=='Markov':
    import fit
    from scipy.stats import qmc
    SOBOL=5*qmc.Sobol(1,scramble=True,seed=61037).random_base2(7)[:88,0]
    STARTS=[(i,r,t) for i,(r,t) in enumerate(zip(fit.INPUT['starts'],SOBOL,strict=True))]
else:
    assert MODEL=='BASE'
    from solver import solve
    from polish import improve,get_best

def run_markov(row):
    fit.Y=np.array(row['hits'],dtype=float)/row['n']
    attempts=[]
    for task in STARTS:
        try:
            attempts.extend(fit.one(task))
        except Exception as e:
            attempts.append(dict(i=task[1][0],stage='error',error=str(e),success=False))
    good=[s for s in attempts if 'score' in s and np.isfinite(s['score'])]
    if not good:return attempts,None
    best=min(s['score'] for s in good)
    tied=[s for s in good if s['success'] and s['score']-best<=1e-7]
    pick=min(tied,key=lambda s:(s['stage']=='refine',s['i'])) if tied else None
    if pick is None:return attempts,None
    p=fit.singles(fit.C,pick['params'])
    return attempts,dict(theta=pick['params'],p=p.tolist(),loss=pick['score'],
                          converged=pick['success'],method=pick['stage'],index=attempts.index(pick))
def run_base(row):
    starts=solve(row)['fits']
    attempts=starts+improve((row,starts))['fits']
    winner=get_best(attempts)
    return attempts,dict(theta=winner['theta'],p=winner['p'],loss=winner['D']*500/row['n'],
                          converged=winner['ok'],method=winner['alg'],index=attempts.index(winner))
def execute(row):
    try:
        assert set(row)=={'id','n','hits'} and len(row['hits'])==5 and row['n']==350
        attempts,w=(run_markov if MODEL=='Markov' else run_base)(row)
        error=None if w is not None else 'No valid selection within the archived rules'
        if w is not None and not (np.isfinite(w['loss']) and np.isfinite(w['theta']).all()
                                 and all(0<v<1 for v in w['p'])):
            w,error=None,'Invalid numerical endpoint'
        return dict(id=row['id'],attempts=attempts,winner=w,error=error)
    except Exception:
        return dict(id=row['id'],attempts=[],winner=None,error=traceback.format_exc())
if __name__=='__main__':
    data=json.loads(Path('singles.json').read_text())
    assert len(data)==64 and [r['id'] for r in data]==list(range(64))
    start=time.monotonic()
    with Pool(8) as pool,open(sys.argv[2],'x') as f:
        for i,r in enumerate(pool.imap_unordered(execute,data,chunksize=1),1):
            print(json.dumps(r,allow_nan=False),file=f,flush=True)
            if r['error']:print(MODEL,r['id'],r['error'],flush=True)
            if i%4==0:print(MODEL,i,round(time.monotonic()-start,1),flush=True)
