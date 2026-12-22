"""Full five-dimensional multistart optimization. No rate or mixture weight is fixed."""
import numpy as np
from model import C,Y,integrated,fitp,loss,start_from_scales
from scipy.optimize import minimize
from scipy.stats import qmc
import json
from multiprocessing import Pool

def encode(t):
    q,h,v,u,a=t
    return np.array([np.log(q),np.log(h),np.log(u),v/u,a])
def decode(x):
    q,h,u,r,a=x
    return np.array([np.exp(q),np.exp(h),np.exp(u)*r,np.exp(u),a])
def score(x):
    q,h,u,r,a=x
    if not (0<=r<=1 and 0<=a<=1 and -32<q<22 and -32<h<22 and -32<u<22):
        return 2e5+float(x@x)
    theta=decode(x)
    b,H,V,U=integrated(theta)
    # Evaluation guards for extremely stiff systems, well beyond selected solution.
    if b>80 or H>240 or U>25 or V>5:
        return 1e5+b+H+U+V
    return loss(fitp(theta,tol=5.e-15))

def optimize(task):
    i,t,cap,factor=task
    x=encode(t)
    dr=.04*factor if x[3]<.95 else -.04*factor
    da=.055*factor if x[4]<.93 else -.055*factor
    s=np.tile(x,(6,1))
    s[1:]+=np.diag([.21*factor,.14*factor,.11*factor,dr,da])
    assert np.linalg.matrix_rank(s[1:]-s[0])==5
    r=minimize(score,x,method='Nelder-Mead',
        options=dict(initial_simplex=s,maxfev=cap,xatol=2e-5,fatol=2e-9,adaptive=True))
    theta=decode(r.x)
    p=fitp(theta)
    return dict(i=int(i),score=loss(p),start=list(t),theta=theta.tolist(),
                integrated=integrated(theta).tolist(),p=p.tolist(),success=bool(r.success),nfev=r.nfev)

def starts():
    s=qmc.Sobol(5,scramble=True,seed=61037).random_base2(6)
    for x in s:
        b=.025*np.power(34/.025,x[0])
        h=.4*np.power(65/.4,x[1])
        v=.23+.43*x[2]
        u=v/(.105+.88*x[3])
        a=.055+.89*x[4]
        yield start_from_scales(b,h,v,u,a)

def execute(tasks,fname,workers=8):
    with Pool(workers) as pool, open(fname+'.jsonl','w') as f:
        for record in pool.imap_unordered(optimize,tasks):
            print(json.dumps(record),file=f,flush=True)
            print(record['i'],round(record['score'],7),np.round(record['integrated'],5),
                np.round(record['p'],5),record['success'],flush=True)
if __name__=='__main__':
    execute([(i,t,925,1.) for i,t in enumerate(starts())],'starts')
