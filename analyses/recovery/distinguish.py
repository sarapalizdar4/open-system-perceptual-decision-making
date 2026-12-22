"""Fixed two-point comparison on simulated counts. No fitting and no prediction data."""
import numpy as np,pandas as pd,json
from scipy.special import xlogy
from itertools import permutations
g=json.load(open('generators.json'));ds=json.load(open('datasets.json'));rows=[]
for n in [350,3500]:
    for k,j in permutations(g,2):
        pts=[r['hits'] for r in ds if r['generator']==k and r['n']==n]
        a=np.array(pts);p=np.array(g[k]['p']);q=np.array(g[j]['p'])
        dif=(a*np.log(p/q)+(n-a)*np.log((1-p)/(1-q))).sum(1)
        expected=n*(xlogy(p,p/q)+xlogy(1-p,(1-p)/(1-q))).sum()
        assert len(pts)==64
        rows.append(dict(n=n,truth=k,alternative=j,expected_twice_LL_gap=2*expected,
            max_abs_single_pp=100*np.abs(p-q).max(),true_higher=(dif>0).sum(),other_higher=(dif<0).sum(),ties=(dif==0).sum(),
            mean_twice_LL_gap=2*dif.mean(),rmse_diff_pp=100*np.mean((p-q)**2)**.5))
f=pd.DataFrame(rows)
f.to_csv('fixed_pair_checks.csv',index=False)
print(f[f.truth.isin(['BASE','C00327'])&f.alternative.isin(['BASE','C00327'])].round(5).to_string(index=False))
