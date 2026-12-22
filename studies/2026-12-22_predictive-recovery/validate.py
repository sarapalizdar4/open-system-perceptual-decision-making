"""Read-only checks on completed files. No simulated choices, fits or predictions."""
from experiment import *
from generate import get_truths
from freeze import read_freeze, audit_logs
from math import dist,isclose
from collections import Counter
from scipy.stats import binomtest

def verify(out):
    verify_hashes(load(out/'generation.json'),out)
    verify_hashes(load(out/'prediction_hash.json'),out)
    lock=read_freeze(out)
    check(lock==audit_logs(out),'reevaluate selection against all logged attempts')
    design=load(out/'design.json')
    check(design['truths']==get_truths(),'generating vectors or probabilities changed')
    check(design['simulation_assumption'] and design['n']==350 and design['pulse_ms']==120
          and design['gap_ms']==0 and design['coherence_pct']==C and design['orders']==ORDERS,'design')
    predictions=load(out/'predictions.json')
    check(predictions['fit_hash']==digest(out/'freeze.json') and predictions['orders']==ORDERS,'transfer')
    verify_hashes(predictions['transfer_sources'])
    summary=load(out/'summary.json')
    verify_hashes(summary['hashes'],out)
    held=load(out/'heldout.json')
    with (out/'scores.csv').open() as f:scores=list(csv.DictReader(f))
    totals={m:Counter() for m in MODELS}
    check(len(scores)==64 and summary['tie_tolerance_pp']==1e-8,'dataset count and tolerance')
    suites=zip(lock,predictions['predictions'],design['seeds'],held,scores,strict=True)
    for j,(locked,prop,key,y,row) in enumerate(suites):
        g=MODELS[j%2]
        check(j==locked['id']==prop['id']==key['id']==y['id']==int(row['id']),'ID')
        check(key['generator']==g==row['generator'] and key['rep']==int(row['rep'])==j//2,'generator')
        for k,block in enumerate(('seed_single','seed_double')):
            check(key[block]==[20261222,j%2,j//2,k],'seed')
        check(y['n']==350 and len(y['hits'])==6 and all(0<=v<=350 for v in y['hits']),'choices')
        for v,(a,b) in zip(y['hits'],ORDERS,strict=True):
            check(v==int(row[f'{a}_to_{b}_hits']),'transcribed counts')
        errors=[]
        for m in MODELS:
            pred=prop[m]
            if pred['p'] is None:
                check(pred['error'] and not row[m+'_rmse_pp'],'missing score accounting')
                continue
            check(pred['error'] is None and pred['first_pulse_error']<1e-10,'state propagation')
            check(str(locked[m]['converged'])==row[m+'_converged'],'fit flag')
            for (a,b),v in zip(ORDERS,pred['p'],strict=True):
                check(v==float(row[f'{a}_to_{b}_{m}_prob']) and 0<=v<=1,'order or units')
            rmse=dist([350*v for v in pred['p']],y['hits'])*100/(350*6**.5)
            check(abs(rmse-float(row[m+'_rmse_pp']))<1e-11,'RMSE')
            errors.append(rmse)
        win=('unscorable' if len(errors)<2 else 'tie' if abs(errors[0]-errors[1])<=1e-8
             else MODELS[errors.index(min(errors))])
        check(win==row['winner'] and str(win==g)==row['recovered'],'winner')
        totals[g][win]+=1
    for m in MODELS:
        r=summary['rows_by_generator'][m]
        check(sum(totals[m].values())==r['n']==32 and all(totals[m][k]==r[k] for k in
              MODELS+['tie','unscorable']),'matrix')
        k=totals[m][m]
        check(r['rate']==k/32 and r['correct']==k,'recovery')
        ci=binomtest(k,32).proportion_ci(confidence_level=.95,method='wilson')
        check(all(isclose(a,b,abs_tol=1e-12) for a,b in zip(ci,r['wilson95'],strict=True)),'Wilson')
        d=summary['optimization'][m]
        check(d['missing_fit_ids']==[r['id'] for r in lock if not r[m]],'missing')
        check(d['unconverged_selected_ids']==[r['id'] for r in lock if r[m] and not r[m]['converged']],'flags')
        check(d['failed_transfer_ids']==[r['id'] for r in predictions['predictions']
               if lock[r['id']][m] and r[m]['error']],'transfer failures')
        log=[v for r in rows(out/(m+'_search.jsonl')) for v in r['attempts']]
        check(sum(x['attempts'] for x in d['attempts'].values())==len(log) and
              sum(x['unsuccessful'] for x in d['attempts'].values())==
              sum(not v.get('ok',v.get('success')) for v in log),'solver accounting')
    print('Verified all 64 datasets, 128 fit records, archived selections, hashes, scores and Wilson intervals.')

if __name__=='__main__':verify(Path(sys.argv[1]).resolve())
