"""Bounded single-only fit. Run once in a new output directory."""
import argparse, json
from pathlib import Path
from multiprocessing import Pool
import numpy as np
from scipy.optimize import minimize
from scipy.stats import qmc
from model import HERE, T, singles, score, jacobian, digest, write

INPUT = json.loads((HERE/'single_inputs.json').read_text())
C,Y = np.array(INPUT['c']),np.array(INPUT['y'])
BOUNDS=[(-32.,np.log(50/T)),(0.,1.),(0.,5.)]

def decode(z):
    d=np.exp(z[0])
    return np.array([z[1]*d,d,z[2]/T])

def objective(z):
    m,d,lam=decode(z)
    if T*m/2>5 or T*d/2>25+1e-12:
        return 1e5+T*(m+d)/2
    return score(Y,singles(C,(m,d,lam)))

def record(i,stage,x0,a):
    return dict(i=i,stage=stage,start=decode(x0).tolist(),params=decode(a.x).tolist(),
                score=float(a.fun),success=bool(a.success),message=str(a.message),
                nfev=int(a.nfev),nit=int(a.nit))

def one(task):
    idx,(i,m,d),l=task
    start=np.array([np.log(d),m/d,l])
    factor=1. if idx<64 else .65
    step=factor*np.array([.11,.04 if m/d<.95 else -.04,.275 if l<4.7 else -.275])
    simplex=np.vstack([start,start+np.diag(step)])
    assert np.linalg.matrix_rank(simplex[1:]-start)==3
    a=minimize(objective,start,method='Nelder-Mead',bounds=BOUNDS,
               options=dict(adaptive=True,initial_simplex=simplex,xatol=2e-5,
                            fatol=2e-9,maxfev=925 if idx<64 else 720))
    results=[record(i,'NM',start,a)]
    if not a.success:
        b=minimize(objective,a.x,method='L-BFGS-B',bounds=BOUNDS,
                  options=dict(maxiter=55,maxls=16,ftol=1e-12,gtol=3e-6,maxfun=3600))
        results.append(record(i,'refine',a.x,b))
    return results

def run(out):
    out.mkdir(parents=True,exist_ok=False)
    assert len(INPUT['starts'])==88
    values=5*qmc.Sobol(1,scramble=True,seed=61037).random_base2(7)[:88,0]
    tasks=[(i,r,v) for i,(r,v) in enumerate(zip(INPUT['starts'],values,strict=True))]
    with Pool(8) as pool:
        rows=[s for group in pool.map(one,tasks,chunksize=1) for s in group]
    write(out/'search.json',rows)
    best=min(r['score'] for r in rows)
    tied=[r for r in rows if r['success'] and r['score']-best<=1e-7]
    if not tied:
        raise RuntimeError('No converged solution in original tie tolerance')
    selected=min(tied,key=lambda r:(r['stage']=='refine',r['i']))
    t=np.array(selected['params'])
    p=singles(C,t)
    assert abs(score(Y,p)-selected['score'])<1e-9
    jac=jacobian(C,t)
    # Derivative in relative rate coordinates. Also report raw sensitivities at a bound.
    sv=np.linalg.svd(jac*t,compute_uv=False)
    coef=np.array([q['params'] for q in tied])
    result=dict(parameters=['m_per_s_per_pct','d_per_s_per_pct','lambda_per_s'],
        params=t.tolist(),selected=selected,lambda_T=T*t[2],coherence_pct=C.tolist(),
        observed=Y.tolist(),fitted=p.tolist(),scaled_KL=score(Y,p),
        RMSE_pp=100*np.sqrt(np.mean((Y-p)**2)),MAE_pp=100*np.mean(abs(Y-p)),
        R2=1-np.sum((p-Y)**2)/np.sum((Y-Y.mean())**2),
        starts=len(tasks),converged_NM=sum(r['success'] and r['stage']=='NM' for r in rows),
        refined=len(rows)-88,tied_converged=len(tied),tied_min=coef.min(0).tolist(),
        tied_max=coef.max(0).tolist(),jacobian_raw=jac.tolist(),
        sensitivity_log_singular_values=sv.tolist(),log_rank=int(np.linalg.matrix_rank(jac*t)),
        raw_rank=int(np.linalg.matrix_rank(jac)),gradient_raw=(1000*jac.T@((p-Y)/(p*(1-p)))).tolist())
    write(out/'frozen.json',result)
    paths=[HERE/z for z in ('PROTOCOL.md','single_inputs.json','model.py','fit.py')]
    hashes={z.name:digest(z) for z in paths+[out/'search.json',out/'frozen.json']}
    write(out/'freeze_manifest.json',hashes)
    for k in ('frozen.json','search.json','freeze_manifest.json'):
        (out/k).chmod(0o444)
    print(json.dumps({k:v for k,v in result.items() if k!='jacobian_raw'},indent=2))
    print(hashes['frozen.json'])

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('out',type=Path)
    run(a.parse_args().out)
