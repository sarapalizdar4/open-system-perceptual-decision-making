"""Refine each single-only estimate with a bound-constrained trust-region method."""
from solver import *
from scipy.optimize import least_squares
from fit import execute
def refine(y,n,s,cap=20):
    # The signed square roots of binomial deviance reproduce the same objective.
    x=np.array(s['x']); a=s['theta'][-1]
    lo=np.log([1.e-8,1.e-8,1.e-9,1.e-9]);hi=np.log([80.,240.,5.,25.])
    # parameterize by d and drift/diffusion fraction to enforce positive rates
    lo[2]=0.;hi[2]=1.
    z=np.array([np.log(x[0]),np.log(x[1]),x[2]/x[3],np.log(x[3])])
    def decode(q):
        b,h,r,u=q
        return np.array([np.exp(b),np.exp(h),np.exp(u)*r,np.exp(u)])
    best=[s['D'],x];calls=0
    def chunks(q):
        nonlocal calls
        calls+=1
        w=decode(q)
        if w[2]>5:return np.full(5,300.+w[2])
        p=fast(w,a)
        if np.any((p<=0)|(p>=1)):return np.full(5,300.)
        residuals=(2*n)*(xlogy(y,y/p)+xlogy(1-y,(1-y)/(1-p)))
        d=float(residuals.sum())
        if d<best[0]:best[:]=d,w
        return np.sign(p-y)*np.sqrt(np.maximum(0.,residuals))
    r=least_squares(chunks,np.clip(z,lo,hi),bounds=(lo,hi),x_scale=[.3,.15,.035,.15],
                max_nfev=cap,ftol=1.e-6,gtol=1.e-6,xtol=2.e-6,diff_step=2e-5)
    w=best[1];t=start_from_scales(*w,a);p=fitp(t)
    return dict(x=list(w),theta=list(t),p=list(p),D=dev(y,n,p),alg='TRF',ok=bool(r.success),code=int(r.status),
             calls=calls,search_diff=abs(dev(y,n,p)-best[0]),initial=x.tolist())
def get_best(fits):
    md=min(s['D'] for s in fits)
    return min((s for s in fits if s['D']<=md+1e-8),key=lambda s:(not s['ok'],s['D']))
def improve(arg):
    row,starts=arg
    y=np.array(row['hits'])/row['n'];n=row['n']
    s=get_best(starts)
    extra=[refine(y,n,s)]
    # If two distinct basins compete, polish the other seed as a check.
    other=min((k for k in starts if np.max(abs(np.log(np.maximum(k['x'],1e-15)/np.maximum(s['x'],1e-15))))>.50 and k['D']<=s['D']+.5),key=lambda r:r['D'],default=None)
    if other is not None:extra.append(refine(y,n,other,14))
    u=get_best(starts+extra)
    if not any(t['ok'] and t['D']<=u['D']+.01 for t in starts+extra):
        extra.append(local(y,n,u['x'],u['theta'][-1],cap=75,span=.18))
    return dict(id=row['id'],fits=extra)
def tasks():
    starts={r['id']:r['fits'] for r in map(json.loads,open('multistart.jsonl'))}
    ds=json.load(open('datasets.json'));assert len(starts)==len(ds)==512
    return [(r,starts[r['id']]) for r in ds]
if __name__=='__main__':execute(improve,tasks(),'polished')
