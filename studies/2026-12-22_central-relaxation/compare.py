"""Generate six fixed predictions and evaluate them against archived aggregates once."""
import argparse, csv, json
from pathlib import Path
import numpy as np
from scipy.linalg import expm
from model import HERE, T, X, W, P0, R, U, D, generator, digest, write, score
from test_freeze import verify

PAIRS=[(3.2,6.4),(3.2,12.8),(6.4,12.8)]
ORDERS=[order for w,s in PAIRS for order in ((w,s),(s,w))]
NAMES=['Kiani_pooled','Markov','BASE','C00327_exploratory']

def extract():
    root=HERE.parents[1]/'analyses'
    files=['double/ordered_accuracy.csv','double/kiani_fig3.csv','single/summary.json',
           'ablation/archived_full_models.json','exploration/examples.json']
    def rows(name):
        with (root/name).open() as stream: return list(csv.DictReader(stream))
    def data(name): return json.loads((root/name).read_text())
    original,obs=rows(files[0]),rows(files[1])
    a=data(files[3])
    assert data(files[4])['middle']=='C00327'
    assert a['BASE']['theta']==data(files[2])['selected_run']['theta']
    assert [(float(v['first_coherence_pct']),float(v['second_coherence_pct'])) for v in original]==ORDERS
    assert [(float(v['first_pct']),float(v['second_pct'])) for v in obs]==ORDERS
    assert all(v['gaps_pooled_ms']=='0, 120, 360, 1080' for v in obs)
    o=[float(v['correct_pct']) for v in obs]
    assert o==[float(v['observed_pooled_gaps_pct']) for v in original]
    b=[float(v['model_0ms_pct']) for v in original]
    np.testing.assert_allclose(b,100*np.array(a['BASE']['double']),rtol=0,atol=1e-10)
    return dict(order=ORDERS,pooled_gaps_ms=[0,120,360,1080],Kiani_pct=o,BASE_pct=b,
                C00327_exploratory_pct=[100*p for p in a['C00327']['double']],
                single={k:dict(p=v['p'],theta=v['theta']) for k,v in a.items()},
                source_sha256={k:digest(root/k) for k in files})

def predict(t):
    m,d,lam=t
    g={v:generator(v,*t) for v in sorted(set(sum(PAIRS,())))}
    E={v:expm(T*q) for v,q in g.items()}
    y=[]
    for a,b in ORDERS:
        first=E[a]@P0
        second=E[b]@first
        assert min(second)>-1e-12 and abs(second.sum()-1)<1e-11
        y.append(100*(W@second))
    A=generator(1,m,d,0)
    B=A@R-R@A
    readout=W@B@P0
    assert abs(readout-m*P0[20:23].sum()/2)<1e-13
    report=[]
    for a,b in PAIRS:
        comm=g[b]@g[a]-g[a]@g[b]
        np.testing.assert_allclose(comm,lam*(b-a)*B,atol=1e-10,rtol=1e-12)
        report.append(dict(weak=a,strong=b,commutator_frobenius_per_s2=np.linalg.norm(comm),
                           final_population_L1=np.linalg.norm(E[b]@E[a]@P0-E[a]@E[b]@P0,ord=1)))
    checks=dict(max_generator_column_residual=max(np.max(abs(q.sum(0))) for q in g.values()),
                max_propagator_mass_error=max(np.max(abs(z.sum(0)-1)) for z in E.values()),
                min_propagator_entry=min(z.min() for z in E.values()),
                readout_unit_commutator=readout,pairs=report)
    return y,checks

def table(path,head,rows):
    with path.open('x',newline='') as stream:
        writer=csv.writer(stream,lineterminator='\n')
        writer.writerow(head)
        writer.writerows(rows)

def compare(out,archive=False):
    f=verify()
    pred,checks=predict(f['params'])
    out.mkdir(exist_ok=True,parents=True)
    write(out/'markov_prediction.json',dict(orders=ORDERS,accuracy_pct=pred,checks=checks,
              fit_sha256=digest(HERE/'results/frozen.json')))
    # Sequence and fit have been saved. Only now load the benchmark tables.
    if archive: write(HERE/'benchmarks.json',extract())
    other=json.loads((HERE/'benchmarks.json').read_text())
    assert [tuple(x) for x in other['order']]==ORDERS
    acc=np.array([other['Kiani_pct'],pred,other['BASE_pct'],other['C00327_exploratory_pct']]).T
    delta=acc[::2]-acc[1::2]
    single=np.array([f['observed'],f['fitted'],other['single']['BASE']['p'],
                     other['single']['C00327']['p']]).T
    table(out/'orders.csv',['first_pct','second_pct',*NAMES],
          [list(pair)+list(v) for pair,v in zip(ORDERS,acc)])
    table(out/'recency.csv',['weak_pct','strong_pct',*NAMES],
          [list(pair)+list(v) for pair,v in zip(PAIRS,delta)])
    table(out/'singles.csv',['coherence_pct','Kiani_Fig2A',*NAMES[1:]],
          [[c]+list(v*100) for c,v in zip(f['coherence_pct'],single)])
    metrics=[]
    y=single[:,0]
    for j in [1,2,3]:
        p=single[:,j]
        e=p-y
        de=acc[:,j]-acc[:,0]
        metrics.append([NAMES[j],score(y,p),100*np.sqrt(np.mean(e**2)),100*np.mean(abs(e)),
                        1-sum(e**2)/sum((y-y.mean())**2),np.sqrt(np.mean(de**2))])
    table(out/'metrics.csv',['model','scaled_KL','single_RMSE_pp','single_MAE_pp','single_R2','double_RMSE_pp'],metrics)
    print('Verified freeze',digest(HERE/'results/frozen.json'))
    verify()

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('out',type=Path)
    p.add_argument('--extract',action='store_true',help='First run inside the source repository only.')
    args=p.parse_args()
    compare(args.out,args.extract)
