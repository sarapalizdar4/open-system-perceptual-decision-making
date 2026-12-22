"""Small-to-large perturbations of each single-pulse refit with five free coordinates."""
from survey import *
def endpoints():
    records={r['i']:r for r in map(json.loads,open('refits.jsonl'))}
    inter=list(map(json.loads,open('polished.jsonl')))
    assert len(records)==33 and len(inter)==sum(not r['success'] for r in records.values())
    for r in inter:
        if r['score']<=records[r['i']]['score']: records[r['i']]=r
    return [records[k] for k in sorted(records)]
def neighborhoods():
    for r in endpoints():
        i=r['i']
        b,h,v,u=r['integrated']
        for j,(x,y,z,w,a) in enumerate(qmc.Sobol(5,scramble=True,seed=21771+i).random_base2(8)):
            # An equal number of narrower and wider neighborhoods.
            span=.3 if j<128 else 1.
            B=b*np.exp(1.7*span*(2*x-1))
            H=h*np.exp(1.95*span*(2*y-1))
            V=v*np.exp(.29*span*(2*z-1))
            U=u*np.exp(.91*span*(2*w-1))
            if B>80 or H>240 or U>25 or V>5 or V>=U: continue
            yield (f'N{i:02d}-{j:03d}',start_from_scales(B,H,V,U,.04+.92*a))
if __name__=='__main__':evaluate(neighborhoods(),'local')
