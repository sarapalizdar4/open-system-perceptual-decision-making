"""Preserve original baseline, exclude equivalent rates, freeze before any sequence."""
import numpy as np,json,hashlib,os
from pathlib import Path
from scipy.spatial import cKDTree
from collections import Counter
from model import Y,integrated,loss,fitp,products
from neighborhoods import endpoints
def seal():
    rules=json.load(open('rules.json'))['single']
    s=json.load(open('summary.json'))
    baseline=s['selected_run']
    scales=np.array(baseline['integrated'])
    trials=[dict(baseline,key='original',kind='baseline')]
    for r in endpoints():
        trials.append(dict(r,key='F%02d'%r['i'],kind='refit' if r['success'] else 'endpoint'))
    fields={'survey':'broad sample','local':'neighborhood'}
    for t,kind in fields.items():
        rows=list(map(json.loads,open(t+'.jsonl')))
        if t=='survey':assert len(rows)==57344
        else:
            from neighborhoods import neighborhoods
            assert len(rows)==sum(1 for _ in neighborhoods())
        for row in rows:
            row['kind']=kind;trials.append(row)
    ok=[]
    for row in trials:
        t=row['theta']
        rmse=100*np.mean((Y-row['p'])**2)**.5
        row['rmse']=float(rmse)
        if (row['score']<1e6 and rmse<=rules['sensitivity_rmse_pp'] and 0<t[-1]<1 and min(t)>0 and t[3]>=t[2]):
            ok.append(row)
    ok.sort(key=lambda r:(r['kind']!='baseline',r['score'],r['key']))
    rates=np.array([r['integrated'] for r in ok])/scales
    tree=cKDTree(rates); seen=np.zeros(len(rates),bool)
    admitted=[]
    for i,r in enumerate(ok):
        if seen[i]: continue
        seen[tree.query_ball_point(rates[i],.002,p=np.inf)]=True
        t=r['theta']
        assert np.allclose(integrated(t),r['integrated'],rtol=1.e-12)
        assert abs(loss(np.array(r['p']))-r['score'])<1e-8
        adm=dict(id='BASE' if i==0 else f'C{len(admitted):05d}',kind=r['kind'],key=r['key'],
                 theta=t,effective=products(t).tolist(),integrated=r['integrated'],p=r['p'],loss=r['score'],rmse=r['rmse'])
        admitted.append(adm)
    assert np.max(abs(fitp(admitted[0]['theta'])-admitted[0]['p']))<1e-10
    assert len(set(q['key'] for q in admitted))==len(admitted)
    buf=json.dumps(admitted,separators=(',',':'),allow_nan=False).encode()
    report=dict(sha256=hashlib.sha256(buf).hexdigest(),
      rules_sha256=hashlib.sha256(Path('rules.json').read_bytes()).hexdigest(),
      inputs=Counter(r['kind'] for r in trials),eligible=len(ok),merged=len(ok)-len(admitted),
      retained=Counter(r['kind'] for r in admitted),count=len(admitted),
      main=sum(q['rmse']<=5 for q in admitted),band_counts=np.histogram([r['rmse'] for r in admitted],[0]+rules['band_ends_pp'])[0].tolist())
    with open('frozen.json','xb') as f:f.write(buf)
    with open('manifest.json','x') as f:json.dump(report,f,indent=2)
    for name in ('frozen.json','manifest.json','rules.json'):os.chmod(name,0o444)
    print(report)
if __name__=='__main__': seal()
