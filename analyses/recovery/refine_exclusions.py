"""Audit only 95% LR exclusions lacking numerical convergence on the slice.
The frozen estimators, prediction files and coverage.jsonl remain unchanged."""
from profiles import *
from transfer import verified
if __name__=='__main__':
    verified()
    cases=sorted(map(json.loads,open('coverage.jsonl')),key=lambda s:s['id'])
    assert len(cases)==512
    with open('exclusion_audit.jsonl','x') as out:
        for c in cases:
            row=DS[c['id']];y=np.array(row['hits'])/row['n']
            for pr in c['profiles']:
                if pr['include'] or any(s['alg'] in ('B','NM') and s['ok'] and s['D']<=pr['upper_D']+.01 for s in pr['attempts']):continue
                k=pr['k'];q=pr['q'];best=min(pr['attempts'],key=lambda t:t['D'])
                sol=local(y,row['n'],best['x'],.44,alg='NM',cap=290,fixed=k,span=.075)
                sol2=local(y,row['n'],min([best,sol],key=lambda t:t['D'])['x'],.44,alg='B',cap=170,fixed=k,span=.08)
                record=dict(id=c['id'],k=k,initial=pr['upper_D'],extra=[sol,sol2])
                print(json.dumps(record),file=out,flush=True)
                print(c['id'],k,round(pr['upper_D']-c['Dhat'],4),round(min(sol['D'],sol2['D'])-c['Dhat'],4),sol['ok'],sol2['ok'],flush=True)
