"""Fit H=0 on the five archived single-pulse means only. No sequence inputs."""
import numpy as np
from scipy.linalg import expm,expm_frechet
from scipy.optimize import minimize,root
from scipy.stats import qmc
import json,hashlib,os
from pathlib import Path
from model import C,Y,T,loss
from reference import N,MID,_initial,SECONDS
assert N==41 and MID==20 and T==SECONDS==.12
assert np.array_equal(C,3.2*2.**np.arange(5))
pop=_initial().reshape((N,N),order='F').diagonal().copy()
measure=np.zeros(N);measure[MID]=.5;measure[MID+1:]=1
assert abs(measure@pop-.5)<1e-14
def unit(step):
    G=np.zeros((N,N))
    for j in range(N):
        k=j+step
        if 0<=k<N:
            G[k,j]=1.;G[j,j]=-1.
    return G
UP=unit(1);DOWN=unit(-1)
B_m=(UP-DOWN)/2;B_d=(UP+DOWN)/2
def K(c,m,d):
    return (c*(d+m)/2)*UP+(c*(d-m)/2)*DOWN
def singles(m,d):
    # All inputs use the same initial populations. Squaring the exponential
    # exploits the exact doubling of the five single-pulse coherence levels.
    E=expm(T*K(C[0],m,d))
    p=[]
    for i in range(len(C)):
        p.append(measure@E@pop)
        if i<len(C)-1:E=E@E
    return np.array(p)
def objective(x):
    m,d=x
    if not (0<=m<=d and d*T/2<=25 and m*T/2<=5):
        return 2e5+float(x@x)
    return loss(singles(m,d))
def gradient(x):
    m,d=x
    vals=[];der=[]
    for c in C:
        A=T*K(c,m,d)
        e,u=expm_frechet(A,T*c*B_m)
        v=expm_frechet(A,T*c*B_d,compute_expm=False)
        vals.append(measure@e@pop)
        der.append([measure@u@pop,measure@v@pop])
    p=np.asarray(vals)
    return 1000*np.array(der).T@((p-Y)/(p*(1-p)))
def fit():
    assert not Path('frozen_H0.json').exists()
    trials=[]
    for x,y in qmc.Sobol(2,seed=1337,scramble=True).random_base2(5):
        d=.45*800**x
        m=min(24.,d)*(.01+.98*y)
        step=min(.14*d,.5*(d-m))
        simplex=np.array([[m,d],[m+step,d],[m,d*1.1]])
        r=minimize(objective,[m,d],method='Nelder-Mead',
            options=dict(initial_simplex=simplex,xatol=2e-7,fatol=1.e-10,maxfev=700))
        trials.append(dict(start=[m,d],end=r.x.tolist(),score=r.fun,success=bool(r.success),nfev=r.nfev))
    best=min((r for r in trials if r['success']),key=lambda r:r['score'])
    sol=root(gradient,best['end'],tol=1e-10)
    m,d=sol.x
    assert 0<m<d and objective([m,d])<=best['score']+1e-8 and np.max(np.abs(gradient(sol.x)))<1e-8
    p=np.array([measure@expm(T*K(c,m,d))@pop for c in C])
    assert np.max(abs(p-singles(m,d)))<1e-12
    sse=np.sum((p-Y)**2)
    result=dict(H=0,states=N,T_seconds=T,effective_mu_M=m,effective_D_M=d,
        plus_per_pct_s=(d+m)/2,minus_per_pct_s=(d-m)/2,
        coherence_percent=C.tolist(),observed_fraction=Y.tolist(),fitted_fraction=p.tolist(),
        scaled_KL=loss(p),RMSE_pp=100*np.sqrt(sse/len(Y)),MAE_pp=100*abs(p-Y).mean(),
        max_abs_pp=100*max(abs(p-Y)),R_squared=1-sse/np.sum((Y-Y.mean())**2),
        gradient=gradient(sol.x).tolist(),n_starts=len(trials),success_count=sum(z['success'] for z in trials),
        numerically_tied=int(sum(abs(z['score']-loss(p))<1.e-7 for z in trials)))
    Path('single_search.json').write_text(json.dumps(trials,indent=2))
    raw=json.dumps(result,indent=2,allow_nan=False).encode()
    with open('frozen_H0.json','xb') as f:f.write(raw)
    with open('frozen_H0.sha256','x') as f:f.write(hashlib.sha256(raw).hexdigest()+'  frozen_H0.json\n')
    for name in ['frozen_H0.json','frozen_H0.sha256']:os.chmod(name,0o444)
    print(raw.decode())
if __name__=='__main__':fit()
