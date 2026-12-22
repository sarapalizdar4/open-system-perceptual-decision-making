"""Apply the predeclared scoring rule to frozen predictions, with no fitting code invoked."""
from experiment import *
from freeze import read_freeze
from statistics import NormalDist
from math import sqrt

def wilson(k,n):
    z=NormalDist().inv_cdf(.975)
    p=k/n
    center=(p+z*z/(2*n))/(1+z*z/n)
    delta=z*sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return [max(0.,center-delta),min(1.,center+delta)]

def diagnostics(out,m):
    stats={}
    for row in rows(out/(m+'_search.jsonl')):
        for v in row['attempts']:
            name=v.get('stage',v.get('alg'))
            good=v.get('ok',v.get('success'))
            d=stats.setdefault(name,dict(attempts=0,unsuccessful=0,stop_reasons={}))
            d['attempts']+=1
            if not good:
                d['unsuccessful']+=1
                reason=str(v.get('code',v.get('message',v.get('error'))))
                d['stop_reasons'][reason]=d['stop_reasons'].get(reason,0)+1
    return stats

def score(out):
    fits=read_freeze(out)
    verify_hashes(load(out/'prediction_hash.json'),out)
    pr=load(out/'predictions.json')
    verify_hashes(pr['transfer_sources'])
    check(pr['orders']==ORDERS and pr['fit_hash']==digest(out/'freeze.json'),'prediction freeze')
    check([r['id'] for r in pr['predictions']]==list(range(64)),'predictions incomplete')
    # Only now permit test counts and the generator labels into the comparison.
    verify_hashes(load(out/'generation.json'),out)
    design=load(out/'design.json')
    y=load(out/'heldout.json')
    check(design['orders']==ORDERS and design['coherence_pct']==C and design['pulse_ms']==120
          and design['gap_ms']==0 and design['n']==N and design['simulation_assumption'],'conditions')
    records=[]
    details={m:dict(attempts=diagnostics(out,m),missing_fit_ids=[],unconverged_selected_ids=[],
                    failed_transfer_ids=[]) for m in MODELS}
    for j,(key,f,r,t) in enumerate(zip(design['seeds'],fits,pr['predictions'],y,strict=True)):
        check(j==key['id']==f['id']==r['id']==t['id'] and len(t['hits'])==6 and t['n']==N
              and all(isinstance(v,int) and 0<=v<=N for v in t['hits']),'ID or count mismatch')
        truth=key['generator']
        obs=np.array(t['hits'])/N
        row=dict(id=j,generator=truth,rep=key['rep'])
        for m in MODELS:
            pick=f[m]
            if not pick:details[m]['missing_fit_ids'].append(j)
            elif not pick['converged']:details[m]['unconverged_selected_ids'].append(j)
            row[m+'_converged']=pick['converged'] if pick else None
            p=r[m]['p']
            if p is None:
                check(r[m]['error'],'undocumented failure')
                if pick:details[m]['failed_transfer_ids'].append(j)
                rmse=None
            else:
                check(pick and len(p)==6 and all(0<=v<=1 for v in p),'predictions')
                rmse=100*sqrt(np.mean((np.array(p)-obs)**2))
            row[m+'_rmse_pp']=rmse
        a,b=[row[m+'_rmse_pp'] for m in MODELS]
        win=('unscorable' if a is None or b is None else 'tie' if abs(a-b)<=TIE
             else 'BASE' if a<b else 'Markov')
        row.update(winner=win,recovered=(win==truth))
        for i,(u,v) in enumerate(ORDERS):
            label=f'{u}_to_{v}'
            row[label+'_hits']=t['hits'][i]
            for m in MODELS:
                row[label+'_'+m+'_prob']=r[m]['p'][i] if r[m]['p'] is not None else None
        records.append(row)
    summary={}
    for m in MODELS:
        subset=[r for r in records if r['generator']==m]
        check(len(subset)==32,'denominator')
        counts={w:sum(r['winner']==w for r in subset) for w in MODELS+['tie','unscorable']}
        check(sum(counts.values())==32,'accounting')
        summary[m]=dict(n=32,**counts,correct=counts[m],rate=counts[m]/32,
                        wilson95=wilson(counts[m],32))
    with (out/'scores.csv').open('x',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=records[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    (out/'scores.csv').chmod(0o444)
    result=dict(rows_by_generator=summary,optimization=details,
                criterion='Lower held-out six-condition RMSE in percentage points',
                tie_tolerance_pp=TIE,n_per_condition=N,simulation_assumption=True,
                pulse_ms=120,gap_ms=0,hashes={k:digest(out/k) for k in
                           ['predictions.json','heldout.json','scores.csv']})
    save(out/'summary.json',result)
    print(json.dumps(result,indent=2))
if __name__=='__main__':score(Path(sys.argv[1]).resolve())
