"""Summarize the five singly fitted conditions, verify the matrix evolution and diagnose scaling."""
import json,csv
import numpy as np
from model import C,Y,T,NAMES,fitp,products,loss
from reference import check

def change_alpha(theta,new):
    q,h,v,u,a=theta
    return np.array([q*(1-a)/(1-new),h*(1-a)/(1-new),v*a/new,u*a/new,new])

def load(name):
    with open(name+'.jsonl') as f:return [dict(r,stage=name) for r in map(json.loads,f)]
def summarize():
    first=load('starts')+load('extra')
    assert len(first)==88
    ref=[dict(r,stage='refine') for r in load('refine_starts')+load('refine_extra')]
    assert set(r['i'] for r in ref)==set(r['i'] for r in first if not r['success'])
    rows=first+ref
    best=min(r['score'] for r in rows)
    # Differences between scaled scores up to 1e-7 correspond to a sum-KL difference of 1e-10.
    tied=[r for r in rows if r['success'] and r['score']-best<=1e-7]
    tied.sort(key=lambda r:(r['stage']=='refine',r['i']))
    winner=tied[0]
    t=np.array(winner['theta'])
    assert 0<t[-1]<1 and 0<t[2]<t[3] and 0<t[0] and 0<t[1]
    p=fitp(t)
    err=100*(p-Y)
    verification=check(t,C,p)
    assert np.max(abs(p-winner['p']))<1e-8
    alpha_examples=[]
    for a in [.1,.25,.5,.75,.9]:
        theta2=change_alpha(t,a)
        p2=fitp(theta2)
        diff=float(np.max(abs(p2-p)))
        assert diff<1e-10
        alpha_examples.append(dict(alpha=a,theta=theta2.tolist(),probability_error=diff))
    # Local rank check with dimensionless columns in log rates and logit(alpha).
    x=np.r_[np.log(t[:4]),np.log(t[4]/(1.-t[4]))]
    def curve(z):return fitp(np.r_[np.exp(z[:4]),1/(1+np.exp(-z[4]))])
    jac=[]
    for e in np.eye(5)*1e-4:
        jac.append((curve(x-2*e)-8*curve(x-e)+8*curve(x+e)-curve(x+2*e))/(12e-4))
    sv=np.linalg.svd(np.array(jac).T,compute_uv=False)
    ident=dict(range_alpha_tied=[min(r['theta'][-1] for r in tied),max(r['theta'][-1] for r in tied)],
               maximum_probability_spread_vs_selected=float(max(np.max(abs(p-r['p'])) for r in tied)),
               alpha_examples=alpha_examples,singular_values_log_rates_logit_alpha=sv.tolist(),
               rank_above_1e_minus_8=int((sv>1e-8).sum()))
    metrics=dict(RMSE_pp=float(np.mean(err**2)**.5),MAE_pp=float(np.mean(abs(err))),
                 max_absolute_error_pp=float(max(abs(err))),SSE_probability=float(np.sum((p-Y)**2)),
                 R2=float(1-np.sum((p-Y)**2)/np.sum((Y-Y.mean())**2)),
                 sum_Bernoulli_KL=loss(p)/1000,
                 mean_cross_entropy_nats=float(-np.mean(Y*np.log(p)+(1-Y)*np.log(1-p))))
    with open('single_points.csv','w') as f:
        w=csv.writer(f);w.writerow(['coherence_pct','digitized_Kiani_2A_accuracy_pct','fitted_accuracy_pct','fit_minus_data_pp'])
        w.writerows(zip(C,100*Y,100*p,err))
    with open('parameters.csv','w') as f:
        w=csv.writer(f);w.writerow(['parameter','one_optimizer_solution','effective_product','units'])
        units=['per_s_per_pct_point','per_s','per_s_per_pct_point','per_s_per_pct_point','dimensionless']
        w.writerows(zip(NAMES,t,[*products(t),''],units))
    with open('search.csv','w') as f:
        w=csv.writer(f);w.writerow(['start_id','stage','solver_success','evaluations','sum_KL',*NAMES,'p_3_2','p_6_4','p_12_8','p_25_6','p_51_2'])
        for r in sorted(rows,key=lambda x:(x['i'],x['stage']=='refine')):
            w.writerow([r['i'],r['stage'],r['success'],r['nfev'],r['score']/1000,*r['theta'],*r['p']])
    out=dict(physical_duration_s=T,states=41,initial_normal_scale=1.0,neutral_weight=0.5,
        parameters=dict(zip(NAMES,t)),effective_rates=dict(zip(NAMES[:4],products(t))),
        start_count=len(first),refinements=len(ref),converged_count=sum(int(r['success']) for r in rows),
        equivalent_converged_count=len(tied),metrics=metrics,selected_run=winner,
        verification=verification,identifiability=ident)
    with open('summary.json','w') as f:json.dump(out,f,indent=2)
    print(json.dumps({k:v for k,v in out.items() if k!='identifiability'},indent=2))
    print(ident)
if __name__=='__main__':summarize()
