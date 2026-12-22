"""Profile-LR membership at truth. Evaluate after freezing, never reselect."""
from profiles import *
from transfer import verified
from fit import execute
CUT=float(chi2.ppf(.95,1))
def membership(args):
    row,fit=args
    g=G[row['generator']];t=np.array(g['integrated']);n=row['n'];y=np.array(row['hits'])/n
    truth=dev(y,n,np.array(g['p']));unrestricted=fit['D']
    # A feasible point suffices to show membership at the frozen denominator.
    # Aim to certify independently of that denominator when possible.
    result=[]
    for k,q in enumerate(t):
        candidates=[dict(D=truth,x=list(t),alg='truth',ok=True)]
        def val():return min(v['D'] for v in candidates)
        if val()>CUT:
            frozen=force(fit['x'],k,q)
            candidates.append(dict(x=frozen.tolist(),D=at(y,n,frozen),alg='frozen slice',ok=True))
        if val()>CUT and val()-unrestricted>CUT-.20:
            a,b=seeds(y,n,k,q,[t,fit['x']])
            def favor(w):return dev(y,n,fast(w,.46))
            for group in [a,b]:
                sol=local(y,n,min(group,key=favor),.55,cap=77,fixed=k,span=.7)
                candidates.append(sol)
                if val()-unrestricted<CUT-.2:break
            if val()-unrestricted>CUT-.20:
                best=min(candidates,key=lambda s:s['D'])
                sol=local(y,n,best['x'],.28,alg='NM',cap=125,fixed=k,span=.24)
                candidates.append(sol)
        best=min(candidates,key=lambda r:r['D'])
        assert abs(best['x'][k]-q)<1.e-9
        result.append(dict(k=k,q=q,upper_D=best['D'],LR_at_most=best['D']-unrestricted,include=bool(best['D']-unrestricted<=CUT),
                  absolute_certificate=bool(best['D']<=CUT),witness=best['alg'],attempts=candidates))
    return dict(id=row['id'],Dtruth=truth,Dhat=unrestricted,profiles=result)
if __name__=='__main__':
    verified()
    fr=json.load(open('frozen.json'))
    execute(membership,[(w,fr[w['id']]) for w in DS],'coverage')
