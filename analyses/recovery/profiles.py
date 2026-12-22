"""Finite-grid likelihood profiles with explicit optimization of nuisance products."""
from solver import *
from scipy.stats import chi2
import time,os
G=json.load(open('generators.json'))
DS=json.load(open('datasets.json'))
cut=float(chi2.ppf(.95,1))
def force(x,k,q):
    w=np.array(x,dtype=float)
    w[k]=q
    if k==2:w[3]=max(w[3],w[2])
    if k==3:w[2]=min(w[2],w[3])
    return w
def at(y,n,x):
    return dev(y,n,fitp(start_from_scales(*x,.41)))
def grid(g,j):
    # Integrated rates. Each grid also includes the true generating value.
    points=[[.02,.5,2.,5.,10.,15.,20.,30.,40.,55.,70.,80.],
            [.1,2.,6.,10.,15.,20.,25.,30.,40.,55.,75.,105.],
            [.21,.29,.34,.375,.40,.42,.44,.46,.48,.51,.55,.63,.75],
            [.30,.50,.75,1.,1.25,1.5,1.8,2.1,2.6,3.2,4.2,6.,9.]]
    return np.unique(points[j]+[g['integrated'][j]])
def seeds(y,n,k,q,X0):
    # Start on fixed coordinate from (i) truth or single-only fitted point and
    # (ii) an independent broad-bank point near the constrained slice.
    dist=np.abs(np.log(X[:,k]/q))
    score=rank(y,n)
    idx=np.argpartition(dist,900)[:900]
    js=idx[np.argsort(score[idx]+6*dist[idx]**2)[:3]]
    prior=[force(x,k,q) for x in X0]
    other=[force(X[j],k,q) for j in js]
    return prior,other
def profile_point(arg):
    dataset,k,q=arg
    g=G[dataset['generator']]
    if dataset['id']<0:
        n=3500;y=np.array(g['p']);ref=0.
        origin=[g['integrated']]
    else:
        n=dataset['n'];y=np.array(dataset['hits'])/n;ref=dataset['optD']
        origin=[dataset['x'],g['integrated']]
    a,b=seeds(y,n,k,q,origin)
    def favor(v):return dev(y,n,fast(v,.45))
    # Fit the 3 nuisance coordinates separately from each selected start.
    starts=[min(s,key=favor) for s in [a,b]]
    fits=[local(y,n,t,.44,cap=68,fixed=k,span=.7) for t in starts]
    if q==g['integrated'][k]:
        fits.append(dict(x=g['integrated'],D=at(y,n,g['integrated']),ok=False,calls=1,alg='known feasible'))
    best=min(fits,key=lambda r:r['D'])
    return dict(id=dataset['id'],generator=dataset['generator'],n=n,k=k,q=q,product=q/fac[k],baseline=ref,
                LR=best['D']-ref,minimum=best['D'],x=best['x'],fits=[{t:r[t] for t in ['x','D','ok','calls','alg']} for r in fits])
def jobs(real):
    if real:
        fr=json.load(open('frozen.json'))
        rows=[dict(r,optD=fr[r['id']]['D'],x=fr[r['id']]['x']) for r in DS if r['rep']==0]
    else:rows=[dict(id=-1-i,generator=name) for i,name in enumerate(G)]
    return [(r,k,q) for r in rows for k in range(4) for q in grid(G[r['generator']],k)]
if __name__=='__main__':
    import sys
    from multiprocessing import Pool
    real=sys.argv[1]=='sim'
    work=jobs(real)
    name='sim_profiles' if real else 'expected_profiles'
    print(name,len(work),flush=True)
    t=time.monotonic()
    with Pool(int(sys.argv[2])) as pool,open(name+'.jsonl','x') as out:
        for i,r in enumerate(pool.imap_unordered(profile_point,work)):
            print(json.dumps(r),file=out,flush=True)
            if (i+1)%10==0:print(i+1,round(time.monotonic()-t,2),flush=True)
