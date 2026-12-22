"""Rebuild the study report from frozen numerical outputs and plots."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from pathlib import Path
import math, numpy as np,pandas as pd,json,os
from analyze import keys,products,names,outcomes,read,G,lines
for f,n in [('DejaVuSans','D'),('DejaVuSans-Bold','B')]:
    pdfmetrics.registerFont(TTFont(n,os.environ.get('DEJAVU_DIR','/usr/share/fonts/truetype/dejavu')+'/'+f+'.ttf'))
W,H=920,652;L=42;R=W-L;M=R-L
blue='#142E45';ink='#253F54';muted='#465F71';teal='#00756D';gold='#AD521F';grid='#D7E2E9';snow='#F2F6F8';mint='#E7F5F1'
def csv(n):return pd.read_csv(n+'.csv')
rates=csv('rates');diag=csv('diagnostics');pred=csv('uncertainty');truth=csv('truths');df=csv('replicates');control=csv('noiseless');profiles=csv('likelihood_profiles');corr=csv('correlations')
def get(tab,n,g='pooled',sub='all'):
    return tab[(tab['subset']==sub)&(tab.n==n)&(tab.generator==g)]
def q(tab,n,s,g='pooled',sub='all'):
    return get(tab,n,g,sub).loc[tab['rate' if 'rate' in tab else 'outcome']==s].iloc[0]
def pct(v):return f'{100*v:.1f}%'
def sn(v,nd=2):return f'{v:+.{nd}f}'.replace('-','−')
def fmt(v):return f'{v:.2f}'.replace('-','−')
def pair(v):return f'{v.q025:.1f} to {v.q975:.1f}'.replace('-','−')
def key(j):return ['Qμ','QD','Mμ','MD'][j]
def interval(v,unit=''):return f'{v["median"]:.2f}  [{v.q025:.2f}, {v.q975:.2f}]{unit}'.replace('-','−')
def col(c):return HexColor(c)
pdf=Canvas('Kiani_Recovery.pdf',pagesize=(W,H))
pdf.setTitle('Single-pulse parameter recovery and double-pulse prediction uncertainty')
pdf.setAuthor('Quantum Open-System First_Paper')
page=0
def text(x,y,s,size=10,font='D',color=ink,align='l',limit=None):
    s=str(s)
    if limit is not None:
        w=pdfmetrics.stringWidth(s,font,size)
        if w>limit:size=size*limit/w
        if size<7.6:print('small type',page,round(size,1),s)
    pdf.setFillColor(col(color));pdf.setFont(font,size)
    getattr(pdf,dict(l='drawString',r='drawRightString',c='drawCentredString')[align])(x,H-y,s)
def line(y,x=L,end=R,c=grid,lw=1):
    pdf.setStrokeColor(col(c));pdf.setLineWidth(lw);pdf.line(x,H-y,end,H-y)
def box(x,y,w,h,c=snow):pdf.setFillColor(col(c));pdf.rect(x,H-y-h,w,h,stroke=0,fill=1)
def para(x,y,s,w=M,size=11,step=16,color=ink,font='D'):
    words=s.split();s=''
    for word in words:
        if s and pdfmetrics.stringWidth(s+' '+word,font,size)>w:
            text(x,y,s,size,font,color);s='';y+=step
        s=(s+' '+word).lstrip()
    if s:text(x,y,s,size,font,color)
    if y>605:print('text overflow',page,y)
    return y
def head(section,title,subtitle):
    global page
    page+=1
    text(L,31,'41-STATE OPEN SYSTEM     /     '+section.upper(),9.2,'B',teal)
    text(R,31,'SIMULATION STUDY     •     120 ms',9.2,'B',muted,'r')
    line(42)
    text(L,76,title,23,'B',blue,limit=M)
    para(L,98,subtitle,M,10.8,15,muted)
def end():
    line(616);text(L,635,'Synthetic single pulses only     /     No empirical double-pulse outcomes used',9,'D',muted)
    text(R,635,f'QUANTUM OPEN-SYSTEM FIRST_PAPER      /      {page:02}',8.5,'B',muted,'r')
    pdf.showPage()
def section(y,s):text(L,y,s,13.3,'B',blue)
def tbl(y,headers,rows,weights,h=23,size=10.4,hi=(),bold0=True):
    widths=np.array(weights)*M/np.sum(weights);x=L+np.r_[0,np.cumsum(widths[:-1])]
    assert len(headers)==len(weights)
    for i,rec in enumerate([headers]+rows):
        assert len(rec)==len(weights)
        fill=blue if i==0 else mint if (i-1) in hi else snow if i%2 else '#FFFFFF'
        box(L,y,M,h,fill)
        for j,s in enumerate(rec):
            c='#FFFFFF' if i==0 else teal if (i-1) in hi else ink
            f='B' if i==0 or (j==0 and bold0) else 'D'
            text(x[j]+8 if j==0 else x[j]+widths[j]-8,y+h*.5+size*.33,s,size if i else min(size,9.5),f,c,'l' if j==0 else 'r',limit=widths[j]-14)
        y+=h
    line(y)
    if y>606:print('table overflow',page,y)
    return y
def note(y,ttl,s,h=66):
    box(L,y,M,h,mint);box(L,y,3,h,teal)
    text(L+13,y+18,ttl,10.5,'B',teal)
    z=para(L+13,y+36,s,M-26,10.2,14,ink)
    if z>y+h-4:print('note overflow',page,z,y+h)
def picture(k,y,h):
    pdf.drawImage('art/'+k+'.png',L-11,H-y-h,width=M+22,height=h,preserveAspectRatio=True,anchor='c')
def intro():
    head('Findings','Can five single-pulse accuracies identify the model?',
         'Four generating vectors, two trial-count scenarios and 64 independent datasets per cell. All six zero-gap orders were predicted after the single-pulse fits were frozen.')
    for j,(v,l) in enumerate([('512','synthetic datasets'),('4','products from 5 parameters'),(str(int(df.screened.sum()))+' / 512','pass the optimizer screen'),(str(int(df.demonstrable_miss.sum()))+' / 512','demonstrable search misses')]):
        x=L+j*M/4;box(x,130,M/4-5,57,mint if j==0 else snow)
        text(x+11,155,v,18,'B',teal if j==0 else blue)
        text(x+11,174,l,9.1,'D',muted)
    section(215,'Rate recovery across the four generating vectors')
    rows=[]
    for j,k in enumerate(products):
        a,b=[q(rates,n,k) for n in [350,3500]]
        rows.append([key(j),fmt(a.rmse),fmt(b.rmse),fmt(a.r),fmt(b.r),pct(a.within_25pct),pct(b.within_25pct)])
    tbl(226,['Product','RMSE · 350','RMSE · 3,500','r · 350','r · 3,500','Within 25% · 350','Within 25% · 3,500'],rows,[94,104,108,94,94,134,147],24)
    para(L,363,'RMSE is in each product’s own units. The correlation r compares recovered with generating values across four repeated levels. The last columns give the fraction of estimates within ±25% of truth. See page 2 for the product definitions.',M,10,14,muted)
    section(409,'Consequences for the 3.2% / 12.8% recency effect')
    rows=[]
    for g in ['BASE','C00327']:
        a,b=[q(pred,n,'R2',g) for n in [350,3500]]
        rows.append([g,sn(a.truth),interval(a),interval(b)])
    tbl(422,['Generator','True effect','350 choices · median [central 95%]','3,500 choices · median [central 95%]'],rows,[106,118,280,285],24)
    note(516,'The five single-pulse means leave substantial uncertainty.',
        'BASE and C00327 differ by at most 0.43 percentage points on any single pulse. Their true 3.2% / 12.8% recency effects differ by 7.26 points. A close single-pulse fit alone cannot justify a precise order effect. The ranges above describe repeat fits across simulated experiments.',81)
    end()
def design():
    head('Design and symmetry','Five physical parameters, four effective combinations',
         'For each 120 ms pulse the generator depends on four products. The mixing coefficient can change continuously while every predicted probability stays fixed.')
    section(142,'Exact structural check')
    para(L,164,'Write Qμ = (1 − α)μQ, QD = (1 − α)DQ, Mμ = αμM and MD = αDM, where D is σ². For any new α′ between 0 and 1, multiply the two quantum parameters by (1 − α)/(1 − α′) and the two classical parameters by α/α′. All four products, the generator and all predictions are then unchanged.',M,11,16)
    para(L,221,'Numerically, α′ = 0.05, 0.25, 0.50, 0.75 and 0.95 changed the five probabilities by at most 2.22 × 10⁻¹⁶. The Jacobian of the five probabilities with respect to the five log parameters has one null direction. We estimate the four products and pass a representative five-parameter vector to the original solver.',M,11,16)
    section(286,'Generating values')
    rows=[]
    for g in names:
        t=G[g];s=t['jac_log_4_svd']
        rows.append([g,*[fmt(v) for v in t['effective']],f"{t['theta'][-1]:.5f}",f'{s[-1]:.2e}',f'{s[0]/s[-1]:,.0f}'])
    tbl(299,['Vector','Qμ','QD','Mμ','MD','Input α','Smallest σ(J₄)','Condition no.'],rows,[121,88,88,83,83,96,123,117],25)
    para(L,442,'Qμ, Mμ and MD are rates per second per percentage point of coherence. QD is per second. J₄ is the Jacobian with respect to the four log products. Its nonzero singular values support local identifiability at these points. They do not prove a global one-to-one mapping.',M,10,15,muted)
    section(493,'Why these four vectors?')
    para(L,516,'BASE is the original frozen solution. C00327 was an exploratory historical choice requested as a known truth. LOW and HIGH were chosen from a single-only Sobol sample for contrasting quantum coupling and classical diffusion, with single RMSE ≤ 3.35 pp and scaled KL ≤ 22. Neither observed double-pulse results nor simulated double-pulse outcomes were used in this study’s estimator.',M,10.8,16)
    para(L,584,'The recovery and correlation summaries apply to these four fixed vectors. They are descriptive and depend on the sampled region.',M,10.2,15,teal)
    end()
def optim():
    head('Optimization diagnostics','What failed, and what the likelihood cannot distinguish',
         'Each dataset had two independently seeded BOBYQA runs and a separate SciPy Nelder–Mead run. A bounded trust-region fit refined the leading solution. No datasets were discarded from the primary analysis.')
    rows=[]
    for n in [350,3500]:
        for g in names+['pooled']:
            z=get(diag,n,g).iloc[0]
            rows.append([f'{g}  ·  {n:,}',int(z.N),int(z.any_near_stop),int(z.agree),int(z.near_equal_large_rate),int(z.demonstrable_miss),int(z.any_limit),int(z.screened)])
    tbl(131,['Generator · n','Runs','Stop near best','Agree','2× apart','Better found','At limit','Screened'],rows,[143,60,131,84,86,103,84,88],21,9.7,(4,9))
    para(L,381,'Stop near best counts a solver reporting convergence within 0.01 deviance units of the retained fit. Agree requires the two methods’ initial best deviances to differ by ≤ 0.10. The 2× column counts agreements with at least one product more than a factor of two apart. Better found means a feasible point beat the retained deviance by > 0.01 during the post-freeze audit.',M,10.3,15)
    para(L,439,'At limit includes guard hits, drift-to-diffusion ratios near 0 or 1 and very small effective coefficients. These can reflect weak identification. Screened fits meet the stopping and agreement rules with no demonstrated miss. This diagnostic subset is subject to selection and does not guarantee a global optimum.',M,10.3,15)
    section(493,'Noise-free control at 3,500 choices per coherence')
    rows=[]
    for g in names:
        z=control[control.generator==g].iloc[0]
        rows.append([g,f'{max(0,z.D):.6g}',f'{z.max_single_diff_pp:.5g}',*map(lambda k:fmt(z[k]),products)])
    tbl(503,['Vector','Deviance','Max accuracy error (pp)','Qμ','QD','Mμ','MD'],rows,[122,118,186,95,95,95,95],20,9.7)
    end()
def recover():
    head('Product recovery','Recovered rates across independent simulated datasets',
        'Each dot is one retained fit. Diamonds show the generating values, solid vertical lines span the middle 50% and short horizontal marks show medians. Horizontal jitter separates overlapping dots.')
    picture('rates',122,445)
    para(L,587,'The panels have different vertical scales. Values at the upper numerical guard are shown in full. All runs, including optimizer warnings and weakly identified solutions, contribute to this display.',M,10,14,muted)
    end()
def ratetable():
    head('Bias and RMSE','Errors depend on which vector generated the choices',
         'Bias is the signed mean of the estimated product minus its generating value. RMSE combines systematic error and sampling variability. Each row represents 64 repeats at each trial count.')
    rows=[]
    for j,k in enumerate(products):
        for g in names:
            a,b=[q(rates,n,k,g) for n in [350,3500]]
            rows.append([key(j)+'  ·  '+g,fmt(a.truth),sn(a.bias),fmt(a.rmse),fmt(a.sd_est),sn(b.bias),fmt(b.rmse),fmt(b.sd_est)])
    tbl(132,['Product · vector','Truth','Bias 350','RMSE 350','SD 350','Bias 3,500','RMSE 3,500','SD 3,500'],rows,[147,79,88,102,90,98,108,87],21.4,10.1,(0,4,8,12))
    section(521,'Sensitivity to the optimizer screen')
    para(L,540,'For the screened subset, RMSE values in Qμ, QD, Mμ, MD order were '+', '.join(fmt(q(rates,350,k,sub='screened').rmse) for k in products)+' at n = 350 and '+', '.join(fmt(q(rates,3500,k,sub='screened').rmse) for k in products)+' at n = 3,500. The subset can have a different mix of true vectors. The data archive includes stratum-specific results, Monte Carlo standard errors and empirical quantiles.',M,10.5,16)
    end()
def coverage():
    head('Nominal 95% coverage','Does the profile set contain the generating rate?',
         'The likelihood-ratio cutoff is 3.841 for a single product. For each dataset, we tested the known value while leaving the other three products free. A feasible point below the cutoff is enough to confirm inclusion relative to the fitted reference.')
    rows=[]
    for n in [350,3500]:
        for g in names+['pooled']:
            f=get(diag,n,g).iloc[0]
            rows.append([f'{g}  ·  {n:,}',int(f.N),*[f"{int(q(rates,n,k,g).covered)} ({pct(q(rates,n,k,g).coverage)})" for k in products],f"{int(f.joint_include)} ({pct(f.joint_include/f.N)})"])
    tbl(132,['Vector · n','Runs','Qμ','QD','Mμ','MD','Joint, 4 df'],rows,[132,65,123,123,123,123,133],21.1,10.2,(4,9))
    section(389,'How much precision do those counts support?')
    cert=0;bad=0;aud=0
    for k in products:
        cert+=int(df[k+'_abs_cert'].sum());bad+=int(df[k+'_excluded_unresolved'].sum());aud+=int(df[k+'_cover'].sum()-df[k+'_audit_cover'].sum())
    para(L,411,f'Of 2,048 marginal tests, {cert:,} had a feasible deviance ≤ 3.841 even against a hypothetical perfect fit. After a longer search in 11 cases, {bad} apparent exclusions lacked a converged solution near the best constrained deviance. Using the best lower deviance found in the audit as a stricter denominator would remove {aud} inclusions with the same witnesses.',M,10.4,15)
    para(L,469,'The joint column compares the known four-product vector with the retained estimate at a nominal four-degree-of-freedom cutoff of 9.488. Marginal coverage can be high simply because profiles are flat. At 64 replicates, a 95% proportion has a Monte Carlo standard error of about 2.7 percentage points. Wilson intervals for the simulated coverage fractions appear in rates.csv.',M,10.4,15)
    note(535,'Interpret coverage as a numerical diagnostic.', 'Weak directions, rate boundaries and incomplete maximization can break the usual chi-square calibration. Reported inclusion fractions do not establish that the confidence sets have exact 95% coverage.',65)
    end()
def corrpage():
    head('Dependence among fitted rates','How the recovered parameters move together',
         'Cells are Pearson correlations of estimates across repeats with the same generating vector and trial count. The rightmost column first subtracts the mean within each generator. Positive values are teal and negative values are orange.')
    picture('corr',133,344)
    section(509,'Within-generator association and recovery are different questions')
    para(L,531,'Correlated errors can signal compensation between rate products. They can also reflect transitions between different likelihood peaks or boundary solutions. A large correlation here does not establish that a rate is recoverable. The recovery correlations on page 1 instead compare estimated values with their known targets.',M,10.6,16)
    para(L,591,'Both Pearson and Spearman coefficients are available in correlations.csv, including the screened sensitivity analysis.',M,10,14,muted)
    end()
def profpage(mode,n):
    if mode=='expected':
        head('Expected likelihood','The likelihood landscape without sampling noise',
             'At 3,500 choices per coherence the expected deviance for the Hamiltonian slope stays below 0.044 for BASE and 0.016 for C00327 across the grid. We reoptimized the three remaining products at each point. Divide by ten for the 350-choice scale.')
    else:
        head('Simulated likelihood',f'Profiles for the first replicate at n = {n:,}',
             'The same prespecified replicate index was used for every generating vector. Each curve is relative to that dataset’s retained fit. A negative value means that a constrained run found a better feasible point after freezing.')
    picture(mode+str(n),118,437)
    z=profiles[(profiles['mode']==mode)&(profiles.n==n)]
    para(L,572,f'Diamonds mark true products. Triangles indicate values outside the displayed range. The two-start nuisance search met a stopping criterion within 0.01 deviance of the best value at {int(z.near_best_converged.sum())} of {len(z)} grid points. These are numerical upper bounds on minimum deviance at each slice. Lines connect sampled points and may miss narrow or disconnected peaks.',M,9.7,13.7,muted)
    end()
def predpage(acc):
    if acc:head('Frozen predictions','Accuracy uncertainty for all six pulse orders',
        'Every retained fit predicted two consecutive 120 ms pulses at zero gap. Points show medians. The bars span the 2.5th to 97.5th percentiles over 64 repeated single-pulse fits. Diamonds are the corresponding generating model’s exact predictions.')
    else:head('Frozen predictions','Uncertainty in recency by coherence pair',
        'Each effect was computed within a fitted vector as weak → strong minus strong → weak before summarizing across repeats. Positive values favor stronger evidence second. Negative values indicate primacy.')
    picture('acc' if acc else 'effect',121,363)
    if acc:
        section(509,'What the ranges mean')
        para(L,532,'The intervals show variation caused by collecting and fitting a fresh synthetic single-pulse sample. Each point estimate is a model probability. We added no binomial noise to the double-pulse outcomes. These ranges exclude between-subject variability, changes in the model and uncertainty about the true generating vector.',M,10.6,16)
    else:
        section(509,'How well did the fits recover 3.2% / 12.8% recency?')
        a=q(pred,3500,'R2','BASE');b=q(pred,3500,'R2','C00327')
        para(L,531,f'At 3,500 trials per coherence, the central 95% range was {a.q025:.2f} to {a.q975:.2f} pp for BASE and {b.q025:.2f} to {b.q975:.2f} pp for C00327. Only {int(round(a.within_2pp*64))} and {int(round(b.within_2pp*64))} of 64 fits, respectively, were within 2 pp of the generating effect. Each range describes variation across repeated fits. A small positive value can round to zero.',M,10.6,16)
    end()
def predtab(n):
    head('Transfer details',f'All nine predictions at {n:,} choices per coherence',
          'Values are medians with central 95% repeat-fit ranges. Accuracy is in percent. Recency is in percentage points. Columns identify the synthetic generator. All datasets are included.')
    for j in range(2):
        section(145 if j==0 else 374, 'Ordered accuracy (%)' if j==0 else 'Recency (pp)')
        kk=keys[0:6] if j==0 else keys[6:]
        rows=[[outcomes[keys.index(k)],*[interval(q(pred,n,k,g)) for g in names]] for k in kk]
        tbl(158 if j==0 else 387,['First → second' if j==0 else 'Weak / strong',*names],rows,[126,185,185,185,185],26,10.1)
    section(521,'Generating-model effects for reference')
    line1='    •    '.join(g+'   '+', '.join(sn(q(pred,n,k,g).truth) for k in keys[6:]) for g in names[:2])
    line2='    •    '.join(g+'   '+', '.join(sn(q(pred,n,k,g).truth) for k in keys[6:]) for g in names[2:])
    text(L,544,line1,11,'D',teal);text(L,563,line2,11,'D',teal)
    text(L,589,'The three values follow the row order above. Each contrast uses both predictions from the same fitted state evolution.',10,'D',muted)
    end()
def direct():
    head('Practical identifiability','Could the choices distinguish BASE from C00327?',
         'This post-freeze check evaluates each fixed vector on the same simulated single-pulse counts. No optimizer is involved. It measures how often the competing vector has the higher likelihood even though the generating vector is known.')
    t=csv('fixed_pair_checks')
    t=t[t.truth.isin(['BASE','C00327'])&t.alternative.isin(['BASE','C00327'])]
    rows=[]
    for _,v in t.iterrows():
        rows.append([f"{int(v.n):,}",v.truth,v.alternative,f'{v.expected_twice_LL_gap:.3f}',int(v.true_higher),int(v.other_higher),pct(v.other_higher/64)])
    tbl(131,['n','Truth','Competitor','Expected 2Δℓ','Truth wins','Other wins','Other wins (%)'],rows,[68,109,119,124,101,106,135],26,10.6)
    section(289,'What the two vectors imply for the five single-pulse probabilities')
    rows=[]
    for c,u,v in zip(['3.2%','6.4%','12.8%','25.6%','51.2%'],G['BASE']['p'],G['C00327']['p']):
        rows.append([c,f'{100*u:.3f}%',f'{100*v:.3f}%',sn(100*(u-v),3),f'{100*np.sqrt(u*(1-u)/350):.3f}',f'{100*np.sqrt(u*(1-u)/3500):.3f}'])
    tbl(303,['Coherence','BASE','C00327','Difference (pp)','BASE SE · 350','BASE SE · 3,500'],rows,[119,114,114,144,139,145],24,10.4)
    para(L,470,'The standard errors are binomial standard deviations of the observed proportions, expressed in percentage points. The expected twice-log-likelihood gap is 2n times the summed Bernoulli KL divergence between the two known vectors. All recovered vectors remained frozen.',M,10.3,15)
    note(523,'There is an information limit even with perfect optimization.',
         'The alternative won in 54 of 128 samples at n = 350 and 36 of 128 samples at n = 3,500. These results isolate sampling ambiguity from search failures. They describe two specified vectors and give no evidence for a unique optimum in the continuous model.',77)
    end()

def searchcheck():
    x=csv('extended_check')
    s=x[~x.control];assert len(s)==64
    head('Independent check','What changed with a longer optimizer run?',
         'The initial Nelder–Mead run reached its strict stopping criterion in only 24 of 512 datasets. To check the evaluation budget, we reran its independent start for up to 900 evaluations in replicates 0–7 of every design cell and all four noise-free controls.')
    rows=[]
    for n in (350,3500,0):
        v=s[s.n==n] if n else s
        rows.append([f'{n:,}' if n else 'Both',len(v),int(v.ok.sum()),int(v.same_loss.sum()),int((v.same_loss&v.more_than_twofold).sum()),int(v.better.sum()),f"{v.difference.median():+.4f}"])
    tbl(145,['n','Fits','Stopped','Within 0.10','Of those, >2×','Beat frozen','Median ΔD'],rows,[99,80,112,131,149,127,137],23,10.6,(2,))
    para(L,263,'ΔD is the longer run’s deviance minus the retained fit’s deviance. The fourth column counts |ΔD| ≤ 0.10. The next column counts those agreements where a product still differed more than twofold. A lower deviance by more than 0.01 counts as beating the frozen point. Stopping signals numerical convergence and cannot establish a global optimum.',M,10.6,15)
    section(329,'Evidence of search failure')
    para(L,352,f"The retained solver reported convergence in {int(df.winner_stop.sum())} of 512 datasets. Before this extension, the audit demonstrated {int(df.miss_before_extension.sum())} search misses. After pooling the additional feasible endpoints, that count was {int(df.demonstrable_miss.sum())}. This is a lower bound. No fit was replaced. The independent starting methods originally agreed within 0.10 in {int(df.agree.sum())} cases. Of these, {int((df.agree&(df.B_NM_max_logratio>np.log(2))).sum())} differed more than twofold on a product.",M,10.5,15)
    dz=control.loc[control.generator=='BASE'].iloc[0]
    para(L,416,f"The primary estimator recovered all products accurately in three noise-free controls. It failed for BASE. Its selected solver did not converge. It missed the five probabilities by at most {dz.max_single_diff_pp:.4f} pp but predicted {sn(dz.R2)} pp for the 3.2% / 12.8% contrast, versus the true +12.33 pp. The 900-call check lowered BASE deviance from 0.00444 to 0.0000078 but also reached its limit.",M,10.5,15)
    a=q(pred,350,'R2','C00327','screened');b=q(pred,3500,'R2','C00327','screened')
    note(494,'Weak recovery persists when the optimizers agree.',
         f'For C00327, the screened fits gave a median 3.2% / 12.8% effect of {sn(a["median"])} pp at n = 350 ({int(a.N)} fits) and {sn(b["median"])} pp at n = 3,500 ({int(b.N)} fits). Its generating effect was +5.07 pp. The fixed-vector comparison on page 8 isolates sampling ambiguity independently of search performance.',96)
    end()

def methods():
    head('Methods and interpretation','What the simulation tests',
        'Each estimated vector depends only on the five synthetic single-pulse outcomes. No empirical participant choices were fitted. Original model parameters and two additional generators specify the simulated truths.')
    section(140,'Experimental design and trial counts')
    para(L,161,'The five coherences were 3.2, 6.4, 12.8, 25.6 and 51.2 percent. Kiani et al. report five participants with 2,400–3,300 trials each over 42 trial types. Equal allocation would suggest about 286–393 pooled trials per type. Per-coherence denominators could not be verified. Both 350 and 3,500 choices per coherence are hypothetical. Each generator was a fixed homogeneous observer. The five binomial counts were simulated independently in each dataset.',M,10.6,15)
    section(240,'Dynamics and fitting')
    para(L,261,'The 41-state pure initial amplitude is proportional to exp(−x²/4), with x = (j − 21)/20. The Hamiltonian has diagonal μQ c j/41 and neighboring entries DQ. The Markov jump rates are c(DM ± μM)/2. Only inward jumps occur at the endpoints. The coherent and dissipative weights are 1 − α and α. The decision readout adds half the neutral mass to the mass above state 21. T = 0.120 s. Double-pulse trials carry the full density matrix forward without an intervening measurement, reset or delay.',M,10.6,15)
    para(L,347,'Equal n makes the original 1,000 × summed Bernoulli KL loss proportional to binomial deviance, D = 2n × loss / 1,000. Repeated choices are represented by sufficient counts, including perfect or zero accuracy. Each run varies all four effective products. The representative α is randomized by start and the corresponding five physical parameters are retained. The selected run is determined by the single-pulse objective with a convergence tie rule at 10⁻⁸ deviance.',M,10.6,15)
    section(433,'Checks and interpretation')
    check=read('sparse_checks')
    gap=max(max(r['max_double_error'],r['max_single_error']) for r in check)
    para(L,454,f'The archive preserves the frozen fits and their hashes. A separate 1,681-dimensional sparse implementation checked all four generators and the first synthetic dataset in every cell. Maximum absolute probability discrepancy was {gap:.2e}. The optimizer audit compared each retained deviance with feasible single-only alternatives, including constrained profiles, generating points and fitted endpoints. Audit results never changed the selected fit.',M,10.6,15)
    line(534)
    text(L,555,'Trial-count reference',10.4,'B',blue)
    text(L,574,'Kiani, Churchland & Shadlen (2013). Integration of Direction Cues Is Invariant to the Temporal Gap between Them.',10,'D',ink)
    text(L,591,'Journal of Neuroscience 33, 16483–16489. Methods, p. 16484.     doi.org/10.1523/JNEUROSCI.2094-13.2013',9.6,'D',teal)
    pdf.linkURL('https://doi.org/10.1523/JNEUROSCI.2094-13.2013',(L,H-595,R,H-576),relative=0)
    end()
if __name__=='__main__':
    intro();design();optim();recover();ratetable();coverage();corrpage();direct()
    profpage('expected',3500);profpage('replicate0',350);profpage('replicate0',3500)
    predpage(True);predpage(False);predtab(350);predtab(3500);searchcheck();methods();pdf.save()
