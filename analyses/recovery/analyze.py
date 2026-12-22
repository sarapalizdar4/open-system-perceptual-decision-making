"""Summarize frozen fits and subsequent diagnostics. No estimation or reselection."""
import numpy as np,pandas as pd,json,sys
from scipy.special import xlogy
from scipy.stats import chi2
from pathlib import Path
from transfer import verified
from itertools import combinations
def read(name):return json.load(open(name+'.json'))
def lines(name):return [json.loads(l) for l in open(name+'.jsonl')]
def byid(name):return {r['id']:r for r in lines(name)}
G=read('generators');names=list(G)
products=['Qmu','QD','Mmu','MD']
fac=np.array([.12,.12,.06,.06])
keys=['ws1','sw1','ws2','sw2','ws3','sw3','R1','R2','R3']
outcomes=['3.2 → 6.4','6.4 → 3.2','3.2 → 12.8','12.8 → 3.2','6.4 → 12.8','12.8 → 6.4','3.2 / 6.4','3.2 / 12.8','6.4 / 12.8']
physical=['mu_Q','D_Q','mu_M','D_M','alpha_representative']
cval=['3.2','6.4','12.8','25.6','51.2']
CUT=chi2.ppf(.95,1);JOINT=chi2.ppf(.95,4)
def D(y,n,p):return 2*n*np.sum(xlogy(y,y/p)+xlogy(1-y,(1-y)/(1-p)),axis=-1)
def rnd(x):return np.array(x)
def wilson(s,n):
    if n==0:return (np.nan,np.nan)
    p=s/n;z=1.959963984540054;den=1+z*z/n
    h=z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/den
    return (p+.5*z*z/n)/den-h,(p+.5*z*z/n)/den+h
def rmse(e):return float(np.sqrt(np.mean(np.asarray(e)**2)))
def interval(v):
    if len(v):return np.quantile(v,[.025,.5,.975])
    return np.full(3,np.nan)
def stats(y,z):
    y=np.array(y);z=np.array(z);e=z-y
    q=interval(z);qe=interval(e)
    return dict(mean_est=z.mean(),sd_est=z.std(ddof=1),bias=e.mean(),rmse=rmse(e),mae=np.abs(e).mean(),
                q025=q[0],median=q[1],q975=q[2],median_error=qe[1],bias_mcse=e.std(ddof=1)/np.sqrt(len(e)),
                rmse_mcse=(e**2).std(ddof=1)/(2*rmse(e)*np.sqrt(len(e))) if rmse(e)>0 else np.nan)
def profile_rows():
    rows=[]
    for f in ['expected_profiles','sim_profiles']:
        vals=lines(f);assert len(vals)==(216 if f=='expected_profiles' else 432)
        for v in vals:
            q=v['product'];s=G[v['generator']]
            rows.append(dict(mode='expected' if v['id']<0 else 'replicate0',id=v['id'],generator=v['generator'],n=v['n'],rate=products[v['k']],
               product=q,truth=s['effective'][v['k']],deviance=v['minimum'],frozen_deviance=v['baseline'],
               delta=v['LR'],any_converged=any(j['ok'] for j in v['fits']),near_best_converged=any(j['ok'] and j['D']<=v['minimum']+.01 for j in v['fits'])))
    df=pd.DataFrame(rows).sort_values(['id','rate','product'])
    df.to_csv('likelihood_profiles.csv',index=False)
    return df
def assemble():
    verified()
    ds=read('datasets');fr=read('frozen');pri=byid('multistart');post=byid('polished');cov=byid('coverage')
    extra=lines('exclusion_audit')
    needed={(c['id'],pr['k']) for c in cov.values() for pr in c['profiles'] if not pr['include'] and not any(s['alg'] in ('B','NM') and s['ok'] and s['D']<=pr['upper_D']+.01 for s in pr['attempts'])}
    assert {(a['id'],a['k']) for a in extra}==needed and len(extra)==len(needed)
    for audit in extra:
        c=cov[audit['id']];r=c['profiles'][audit['k']]
        assert r['k']==audit['k'] and not r['include']
        r['attempts'].extend(audit['extra'])
        win=min(r['attempts'],key=lambda t:t['D'])
        assert abs(win['x'][r['k']]-r['q'])<1e-8
        r.update(upper_D=win['D'],LR_at_most=win['D']-c['Dhat'],include=win['D']-c['Dhat']<=CUT,absolute_certificate=win['D']<=CUT,witness=win['alg'])
    prof=profile_rows()
    pp=pd.read_csv('predictions.csv',dtype={'id':str},float_precision='round_trip').set_index('id')
    assert pp.index.is_unique and pp.first_max_discrepancy.max()<1.e-10
    pp.loc[:,keys[:6]]*=100
    def predicted(k):return pp.loc[str(k),keys].to_numpy(dtype=float)
    tr=[]
    for g,r in G.items():
        tr.append(dict(generator=g,source_key=r['key'],**dict(zip(physical,r['theta'])),**dict(zip(products,r['effective'])),
            **dict(zip(['single_'+v for v in cval],100*np.array(r['p']))),**dict(zip(keys,predicted(g)))))
    pd.DataFrame(tr).to_csv('truths.csv',index=False)
    rows=[]
    for z in lines('controls'):
        g=z['name'];s=z['best'];t=G[g]
        u=np.array(s['x'])/fac;v=np.array(t['effective'])
        rows.append(dict(generator=g,D=s['D'],winner_status=s['ok'],max_single_diff_pp=100*np.max(abs(np.array(s['p'])-t['p'])),
                 max_relative_rate_error=np.max(abs(u/v-1)),**dict(zip(products,u)),
                 **dict(zip(keys,predicted('expected-'+g)))))
    pd.DataFrame(rows).to_csv('noiseless.csv',index=False)
    # Any pooled endpoint can falsify optimality. Use as an audit only.
    check_pool=[(f['id'],f['p']) for f in fr]+[(k,v['p']) for k,v in G.items()]
    check_pool+=[(str(id)+'_s'+str(j),r['p']) for id in range(len(ds)) for j,r in enumerate(pri[id]['fits']+post[id]['fits'])]
    extended=byid('extended_nm')
    assert set(extended)==set(names)|{d['id'] for d in ds if d['rep']<8}
    extrows=[]
    for case,z in sorted(extended.items(),key=lambda z:str(z[0])):
        opt=z['fit']
        if isinstance(case,int):
            y=np.array(ds[case]['hits'])/z['n']
            baseline=fr[case]
        else:
            y=np.array(G[case]['p'])
            baseline=next(k['best'] for k in lines('controls') if k['name']==case)
        assert abs(D(y,z['n'],np.array(opt['p']))-opt['D'])<1e-8
        diff=opt['D']-baseline['D']
        logratio=np.max(abs(np.log(np.maximum(np.array(opt['x']),1.e-15)/np.maximum(np.array(baseline['x']),1.e-15))))
        extrows.append(dict(case=case,control=isinstance(case,str),generator=z['truth'],n=z['n'],calls=opt['calls'],ok=opt['ok'],
            NM118=z['original_NM'],NM900=opt['D'],frozen=baseline['D'],difference=diff,
            same_loss=abs(diff)<=.10,better=diff<-.01,more_than_twofold=logratio>np.log(2),**dict(zip(products,np.array(opt['x'])/fac))))
    pd.DataFrame(extrows).to_csv('extended_check.csv',index=False)
    initial_pool_size=len(check_pool)
    check_pool+=[('extended_'+str(k),v['fit']['p']) for k,v in extended.items()]
    ppcheck=np.array([q for k,q in check_pool])
    out=[]
    for row in ds:
        id=row['id'];g=row['generator'];n=row['n'];gen=G[g];truth=np.array(gen['effective'])
        opt=fr[id]; c=cov[id]; first=pri[id]['fits'];F=first+post[id]['fits']
        assert id==opt['id'] and len(first)==3 and c['Dhat']==opt['D']
        y=np.array(row['hits'])/n; p=np.array(opt['p']); raw=np.array(opt['theta']); x=np.array(opt['x']); eff=x/fac
        assert np.max(abs(raw[:4]*[1-raw[4],1-raw[4],raw[4],raw[4]]-eff))<1e-8
        bh,hh,v,u=x
        dev=opt['D']; dt=c['Dtruth']
        extreme=bh>=79.99 or hh>=239.99 or v>=4.999 or u>=24.999
        ratios=v/u
        edge=(ratios>=.9999 or ratios<=.0001)
        small=bh<.001 or hh<.001 or u<.001
        ctx=predicted(id);eta=predicted(g)
        b=min(first[:2],key=lambda q:q['D']);nm=first[2]
        gap=abs(b['D']-nm['D'])
        converged=any(s['ok'] and s['D']<=dev+.01 for s in F)
        tests=D(y,n,ppcheck)
        alt=int(np.argmin(tests))
        probes=[q['upper_D'] for q in c['profiles']]
        pview=prof[prof.id==id]
        if len(pview):probes.append(pview.deviance.min())
        aud=min(tests[alt],dt,*probes)
        deficit=dev-aud;miss=deficit>.01
        early_miss=bool(dev-min(tests[:initial_pool_size].min(),dt,*probes)>.01)
        stable=bool(converged and gap<=.1 and not miss)
        alt_eff=abs(np.array(b['x'])-nm['x'])/fac
        pred1=predicted('multistart-'+str(id)+'-'+str(first.index(b)))
        pred2=predicted('multistart-'+str(id)+'-2')
        result=dict(**{k:row[k] for k in ['id','generator','n','rep']},
            **dict(zip(['hits_'+v for v in cval],row['hits'])),**dict(zip(physical,raw)),
            **dict(zip(products,eff)),**dict(zip(['true_'+k for k in products],truth)),
            **dict(zip(['p_'+v for v in cval],p)),**dict(zip(keys,ctx)),**dict(zip(['true_'+k for k in keys],eta)),
            dfit=dev,dtruth=dt,loss=500*dev/n,joint_delta=dt-dev,joint_include=dt-dev<=JOINT,
            fit_single_RMSE_pp=100*rmse(p-y),latent_single_RMSE_pp=100*rmse(p-gen['p']),
            upper_guard=extreme,edge_ratio=edge,very_small=small,any_limit=bool(extreme or edge or small),
            B_vs_NM_gap=gap,B_deviance=b['D'],NM_deviance=nm['D'],B_stop=b['ok'],NM_stop=nm['ok'],
            agree=gap<=.1,any_near_stop=converged,winner_stop=opt['ok'],method=opt['alg'],
            polish_improvement=min(q['D'] for q in first)-dev,
            audit_lowest_D=aud,audit_best_pool_id=check_pool[alt][0],gap_lower_bound=deficit,
            pooled_loss_miss=bool(dev-tests[alt]>.01),truth_beats=bool(dev-dt>.01),
            conditional_beats=bool(dev-min(probes)>.01),demonstrable_miss=bool(miss),
            miss_before_extension=early_miss,screened=stable,evaluations=sum(s['calls'] for s in F),
            B_NM_max_logratio=np.max(abs(np.log(np.maximum(b['x'],1e-16)/np.maximum(nm['x'],1e-16)))),
            B_NM_max_acc_gap=np.max(abs(pred1[:6]-pred2[:6])),B_NM_max_effect_gap=np.max(abs(pred1[6:]-pred2[6:])),
            B_NM_R2_abs=abs(pred1[7]-pred2[7]))
        for term,pr in zip(products,c['profiles']):
            result[term+'_cover']=pr['include']
            result[term+'_abs_cert']=pr['absolute_certificate']
            result[term+'_audit_cover']=pr['upper_D']-aud<=CUT
            result[term+'_LR_upper']=pr['upper_D']-dev
            result[term+'_excluded_unresolved']=bool(not pr['include'] and not any(s['alg'] in ('B','NM') and s['ok'] and s['D']<=pr['upper_D']+.01 for s in pr['attempts']))
        out.append(result)
    df=pd.DataFrame(out);df.to_csv('replicates.csv',index=False)
    return df
def summary(df):
    a=[];b=[];corr=[];checks=[]
    for subset,group in [('all',df),('screened',df[df.screened])]:
        for n in [350,3500]:
            data=group[group.n==n]
            for g in names+['pooled']:
                f=data[data.generator==g] if g!='pooled' else data
                N=len(f)
                if N<2:continue
                meta=dict(subset=subset,n=n,generator=g,N=N)
                keys_d=['any_near_stop','winner_stop','B_stop','NM_stop','agree','demonstrable_miss','truth_beats','pooled_loss_miss','conditional_beats','screened','upper_guard','edge_ratio','very_small','any_limit','joint_include']
                checks.append(dict(**meta,**{k:int(f[k].sum()) for k in keys_d},median_gap=f.B_vs_NM_gap.median(),
                    max_gap=f.B_vs_NM_gap.max(),median_audit_deficit=f.gap_lower_bound.median(),
                    near_equal_large_rate=int(((f.agree)&(f.B_NM_max_logratio>np.log(2))).sum()),
                    near_equal_large_delta=int(((f.agree)&(f.B_NM_R2_abs>2)).sum()),
                    median_prediction_RMSE=f.latent_single_RMSE_pp.median(),median_observation_RMSE=f.fit_single_RMSE_pp.median()))
                for k in products:
                    y=f['true_'+k].to_numpy();z=f[k].to_numpy()
                    count=int(f[k+'_cover'].sum());ci=wilson(count,N)
                    a.append(dict(**meta,rate=k,truth=y[0] if g!='pooled' else None,**stats(y,z),
                        within_25pct=np.mean(abs(z/y-1)<=.25),r=np.corrcoef(y,z)[0,1] if g=='pooled' else None,
                        covered=count,coverage=count/N,wilson_low=ci[0],wilson_high=ci[1],
                        guaranteed_count=int(f[k+'_abs_cert'].sum()),audited_count=int(f[k+'_audit_cover'].sum()),
                        unresolved_exclusions=int(f[k+'_excluded_unresolved'].sum())))
                for k in keys:
                    y=f['true_'+k].to_numpy();z=f[k].to_numpy()
                    b.append(dict(**meta,outcome=k,truth=y[0] if g!='pooled' else None,**stats(y,z),positive_fraction=(z>0).mean(),
                        within_2pp=(abs(z-y)<=2).mean(),near_zero_fraction=(abs(z)<.1).mean()))
                z=f[products]-f.groupby('generator')[products].transform('mean')
                for i,j in combinations(products,2):
                    corr.append(dict(**meta,first=i,second=j,pearson=z[i].corr(z[j]),spearman=z[i].corr(z[j],method='spearman')))
    for fname,rows in [('rates',a),('uncertainty',b),('correlations',corr),('diagnostics',checks)]:
        pd.DataFrame(rows).to_csv(fname+'.csv',index=False)
if __name__=='__main__':summary(assemble())
