"""Descriptive comparisons only. Order-specific observations enter after prediction."""
import json, hashlib, csv
from pathlib import Path
import numpy as np,pandas as pd
from predict_frozen import verified
O=['3.2_6.4','6.4_3.2','3.2_12.8','12.8_3.2','6.4_12.8','12.8_6.4']
D=['delta_3.2_6.4','delta_3.2_12.8','delta_6.4_12.8']
S=['single_'+str(c) for c in [3.2,6.4,12.8,25.6,51.2]]
N=['mu_Q','D_Q','mu_M','D_M','alpha']
E=['eff_'+j for j in N[:-1]]
def observed():
    bar=pd.read_csv('kiani_fig3.csv',float_precision='round_trip')
    assert list(bar.first_pct.astype(str)+'_'+bar.second_pct.astype(str))==O
    assert (bar.gaps_pooled_ms=='0, 120, 360, 1080').all()
    obs=bar.correct_pct.values
    y=pd.read_csv('single_points.csv',float_precision='round_trip').digitized_Kiani_2A_accuracy_pct.values
    return y, obs, obs[::2]-obs[1::2]
def compare():
    fr=verified()
    raw=pd.read_csv('double.csv',float_precision='round_trip')
    assert list(raw.id)==[r['id'] for r in fr] and raw.id.is_unique and len(fr)==json.load(open('manifest.json'))['count']
    assert json.load(open('manifest.json'))['rules_sha256']==hashlib.sha256(Path('rules.json').read_bytes()).hexdigest()
    rules=json.load(open('rules.json'))
    obs_single,obs,rd=observed()
    pred=100*raw[['ws1','sw1','ws2','sw2','ws3','sw3']].values
    assert np.isfinite(pred).all() and np.all((0<=pred)&(pred<=100))
    check=pd.read_csv('pair_comparison.csv')[['model_WS_pct','model_SW_pct']].values.flatten()
    assert np.max(abs(check-pred[0]))<1e-8
    print('max original accuracy discrepancy in pp',np.max(abs(check-pred[0])),'first-pulse checks',raw.first_max_discrepancy.max())
    s=100*np.array([r['p'] for r in fr])
    ds=s-obs_single
    d=pred[:,::2]-pred[:,1::2]
    err=pred-obs
    f=pd.DataFrame({k:[r[k] for r in fr] for k in ['id','kind','key','loss','rmse']})
    assert np.max(abs(np.mean(ds**2,axis=1)**.5-f.rmse))<1e-10
    f['single_MAE']=abs(ds).mean(1)
    f['single_R2']=1-(ds**2).sum(1)/np.sum((obs_single-obs_single.mean())**2)
    f['single_max']=abs(ds).max(1)
    f['band']=np.searchsorted(rules['single']['band_ends_pp'],f.rmse)+1
    f[O]=pred; f[D]=d
    f['double_RMSE']=np.mean(err**2,axis=1)**.5
    f['double_max']=abs(err).max(1)
    f['effect_RMSE']=np.mean((d-rd)**2,axis=1)**.5
    f['peak']=pred[:,4]>np.max(pred[:,[0,1,2,3,5]],1)
    f['ordered']=(d[:,1]>d[:,2])&(d[:,2]>0)
    f['rank']=f.peak & f.ordered
    f['signs_peak']=f['rank']&(d[:,0]<0)
    q=rules['exploratory_comparison']
    f['moderate']=np.abs(d[:,1]-rd[1])<=q['moderate_delta2_tolerance_pp']
    f['match']=f.signs_peak & (d[:,0]>=q['weak_primacy_floor_pp']) & f.moderate
    f['max5']=f.double_max<=q['primary_max_order_error_pp']
    f['max4']=f.double_max<=q['more_stringent_max_order_error_pp']
    f[S]=s; f[N]=[r['theta'] for r in fr];f[E]=[r['effective'] for r in fr]
    f[['err_'+k for k in O]]=err
    f.to_csv('candidates.csv',index=False)
    return f
def choose(f,cap=5.):
    b=f[f['rank']&(f.double_max<=cap)&(f.id!='BASE')].sort_values(['match','effect_RMSE','loss'],ascending=[False,True,True])
    return b.iloc[0] if len(b) else None
def report(f):
    b=f.iloc[0]; a=f[(f.id!='BASE')&(f.rmse<=5)]
    out=[]; ids={}
    def add(key,pool,cap=5):
        row=choose(pool,cap)
        ids[key]=row.id if row is not None else None
    for band in range(1,6):
        g=f[(f.id!='BASE')&(f.band==band)]
        add('band'+str(band),g)
        out.append(dict(band=band,n=len(g),within_5=int(g.max5.sum()),within_4=int(g.max4.sum()),
                   signs_peak=int(g.signs_peak.sum()),signs_peak_5=int((g.signs_peak&g.max5).sum()),
                   match=int(g.match.sum()),match_5=int((g.match&g.max5).sum()),
                   match_4=int((g.match&g.max4).sum()),pick=ids['band'+str(band)]))
    add('primary',a); add('stricter',a,4)
    add('kl10',a[a.loss<=b.loss*1.1])
    add('kl05',a[a.loss<=b.loss*1.05])
    add('kl02',a[a.loss<=b.loss*1.02])
    add('any_error',a,np.inf)
    pd.DataFrame(out).to_csv('bands.csv',index=False)
    print(pd.DataFrame(out).to_string(index=False))
    print(ids)
    subset=f[f.id.isin(['BASE',*ids.values()])]
    print(subset[['id','kind','key','loss','rmse',*D,'double_RMSE','double_max','effect_RMSE',*O]].round(4).to_string(index=False))
    subset.to_csv('highlights.csv',index=False)
    json.dump(ids,open('picks.json','w'),indent=2)
if __name__=='__main__':report(compare())
