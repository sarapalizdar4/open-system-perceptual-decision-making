"""Descriptive comparison only, after frozen predictions are available."""
import csv,json
from pathlib import Path
import numpy as np
from predict import verified
from model import loss,C,Y
def write(name,header,rows):
    with open(name,'w',newline='') as f:
        out=csv.writer(f);out.writerow(header);out.writerows(rows)
def compare():
    f=verified()
    full=json.loads(Path('archived_full_models.json').read_text())
    pairs=json.loads(Path('numerical_checks.json').read_text())['pairs']
    orders=[(r['first'],r['second']) for p in pairs for r in p['orders']]
    bars=list(csv.DictReader(open('kiani_fig3.csv')))
    assert [(float(row['first_pct']),float(row['second_pct'])) for row in bars]==orders
    assert all(r['gaps_pooled_ms']=='0, 120, 360, 1080' for r in bars)
    obs=np.array([float(row['correct_pct']) for row in bars])
    names=['H0','BASE','C00327']
    single=np.array([f['fitted_fraction'],full['BASE']['p'],full['C00327']['p']])
    double=np.array([[r['accuracy'] for pair in pairs for r in pair['orders']],full['BASE']['double'],full['C00327']['double']])
    effects=(double[:,::2]-double[:,1::2])*100
    target=obs[::2]-obs[1::2]
    write('singles.csv',['c_pct','Kiani_pct',*[k+'_pct' for k in names]],zip(C,Y*100,*(100*single)))
    write('orders.csv',['first_pct','second_pct','Kiani_pooled_pct',*[k+'_0ms_pct' for k in names]],
          [[*o,obs[i],*(double[:,i]*100)] for i,o in enumerate(orders)])
    write('recency.csv',['weak_pct','strong_pct','Kiani_pooled_pp',*[k+'_0ms_pp' for k in names]],
          [[*o,target[i],*effects[:,i]] for i,o in enumerate(orders[::2])])
    rows=[]
    for i,k in enumerate(names):
        e=single[i]-Y;z=100*double[i]-obs;v=effects[i]-target
        rows.append([k,loss(single[i]),100*np.sqrt(np.mean(e**2)),100*np.mean(abs(e)),100*np.max(abs(e)),1-e@e/np.sum((Y-Y.mean())**2),
                     np.sqrt(np.mean(z**2)),np.mean(abs(z)),np.max(abs(z)),np.sqrt(np.mean(v**2))])
    write('scores.csv',['model','scaled_KL','single_RMSE_pp','single_MAE_pp','single_max_pp','single_R2','double_RMSE_pp','double_MAE_pp','double_max_pp','order_effect_RMSE_pp'],rows)
    assert np.max(abs(effects[0]-[p['delta_pp'] for p in pairs]))<1e-12
    assert all(abs(rows[i][1]-q)<1e-10 for i,q in enumerate([f['scaled_KL'],full['BASE']['loss'],full['C00327']['loss']]))
if __name__=='__main__':compare()
