"""Exact 41-state single-pulse forward model, multistart and profile support."""
import numpy as np,json,ctypes as ct, nlopt
from pathlib import Path
from scipy.special import xlogy
from model import C,fitp,vec,start_from_scales
from scipy.optimize import minimize
fac=np.array([.12,.12,.06,.06])
bank=np.load('bank.npz')
X=bank['x'];P=bank['p']
keep=((P>0)&(P<1)).all(1)&np.isfinite(P).all(1)
X=X[keep];P=P[keep]
logP=np.log(P);log1P=np.log1p(-P)
f=ct.CDLL(str(Path('search.so').resolve())).evaluate
f.argtypes=[ct.c_double]*5+[vec,ct.c_int,vec,ct.c_double]
f.restype=None
def fast(x,a):
    out=np.empty(5)
    f(*start_from_scales(*x,a),C,5,out,2e-13)
    return out
def dev(y,n,p):
    if not ((p>0)&(p<1)).all():return 1e10
    return float((2*n)*(xlogy(y,y/p)+xlogy(1-y,(1-y)/(1-p))).sum())
def rank(y,n):
    return -2*n*(logP@y+log1P@(1-y))
def local(y,n,x0,alpha=.5,alg='B',cap=96,fixed=-1,span=1.,save=False):
    # Log-integrated products b,h,v and log(u/v). When profiling u or v, the
    # other classical coefficient is parameterized by its own log.
    x0=np.array(x0,dtype=float)
    axes=np.flatnonzero(np.arange(4)!=fixed)
    lo=np.log([1e-8,1e-8,1e-9,1e-9]);hi=np.log([80.,240.,5.,25.])
    z=np.log(x0)
    if fixed<2:
        z[3]=np.log(x0[3]/x0[2]);lo[3]=0.;hi[3]=np.log(25./1e-9)
    elif fixed==2:lo[3]=np.log(x0[2])
    elif fixed==3:hi[2]=np.log(min(x0[3],5.))
    z=np.clip(z,lo,hi)
    def transform(q):
        w=z.copy();w[axes]=q
        x=np.exp(w)
        if fixed<2:x[3]=x[2]*np.exp(w[3])
        if fixed>=0:x[fixed]=x0[fixed]
        return x
    best=[np.inf,x0.copy()];calls=0
    def objective(q,*args):
        nonlocal calls
        calls+=1
        x=transform(q)
        if x[3]>25+1e-10 or x[2]>x[3]+1e-12:return 1e5+100*x[3]
        p=fast(x,alpha);l=dev(y,n,p)
        if l<best[0]:best[:]=l,x
        return l
    steps=np.array([.38,.19,.037,.19])*span
    if n>=3000:steps*=.70
    if x0[3]<.1:steps=np.array([.04,.02,.28,.26])*span
    q=np.ascontiguousarray(z[axes]);step=steps[axes]
    if alg=='B':
        opt=nlopt.opt(nlopt.LN_BOBYQA,len(q))
        opt.set_lower_bounds(lo[axes]);opt.set_upper_bounds(hi[axes])
        opt.set_initial_step(step);opt.set_min_objective(objective)
        opt.set_xtol_abs(np.maximum(step*2.e-4,2.e-6))
        opt.set_ftol_abs(1.e-7);opt.set_maxeval(cap)
        try:
            opt.optimize(q);status=opt.last_optimize_result()
        except (RuntimeError,nlopt.RoundoffLimited,nlopt.invalid_argument) as ex:status=-4
        ok=status in (1,2,3,4)
    elif alg=='NM':
        simplex=np.tile(q,(len(q)+1,1))
        simplex[1:]+=np.diag(np.where(q+step>hi[axes],-step,step))
        rr=minimize(objective,q,method='Nelder-Mead',bounds=list(zip(lo[axes],hi[axes])),
           options=dict(initial_simplex=simplex,xatol=8e-4,fatol=1.e-5,maxfev=cap))
        status=int(rr.status);ok=bool(rr.success)
    xx=best[1];t=start_from_scales(*xx,alpha)
    p=fitp(t);d=dev(y,n,p)
    return dict(x=list(xx),theta=list(t),p=list(p),D=d,alg=alg,ok=ok,code=int(status),calls=calls,
        search_diff=abs(d-best[0]),initial=x0.tolist())
def solve(row):
    y=np.array(row['hits'])/row['n'];n=row['n']
    rng=np.random.default_rng([21937,row['id']])
    # Three separately randomized, disjoint banks of exact single-pulse seeds.
    loss=rank(y,n)
    groups=np.array_split(rng.permutation(len(X)),3)
    starts=[X[g[np.argmin(loss[g])]] for g in groups]
    sols=[local(y,n,t,rng.uniform(.09,.91),alg=a,cap=cap) for t,a,cap in zip(starts,['B','B','NM'],[86,86,118])]
    return dict(id=row['id'],fits=sols)
