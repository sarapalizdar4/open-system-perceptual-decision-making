"""Recovery figures. Generate after analyze.py using only simulated summaries."""
import os
from pathlib import Path
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from analyze import keys,products,names,outcomes,CUT,read
dst=Path('art');dst.mkdir(exist_ok=True)
navy='#142D43';ink='#283E53';muted='#496376';grid='#DDE6EB';teal='#007972';gold='#BD5923'
palette=['#17456C','#007D76','#AD531E','#81539B']
counts=[350,3500];tint=[gold,teal]
symbols=[r'$(1-\alpha)\mu_Q$',r'$(1-\alpha)D_Q$',r'$\alpha\mu_M$',r'$\alpha D_M$']
roles=['Hamiltonian slope','Hamiltonian coupling','Classical drift','Classical diffusion']
def cd(name):return pd.read_csv(name+'.csv')
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.7,'text.color':navy,'xtick.color':muted,'ytick.color':muted,
                    'axes.labelcolor':ink,'axes.titleweight':'bold','axes.titlelocation':'left','axes.titlepad':11,
                    'axes.spines.top':False,'axes.spines.bottom':False,'axes.spines.right':False,'axes.spines.left':False,
                    'axes.axisbelow':True,'figure.facecolor':'white','pdf.fonttype':42,'axes.titlesize':13.2,
                    'xtick.major.size':0,'ytick.major.size':0,'xtick.major.pad':7,'ytick.major.pad':6})
def save(fig,key):
    fig.savefig(dst/(key+'.png'),dpi=170)
    plt.close(fig)
def countlegend(fig,basey=.995,other=None):
    labels=[Line2D([],[],c=col,lw=3,marker='o',ms=6,label=f'{n:,} choices per coherence') for n,col in zip(counts,tint)]
    if other:labels.append(Line2D([],[],c=navy,marker='D',ms=6,ls='',label=other))
    fig.legend(handles=labels,loc='upper center',bbox_to_anchor=(.5,basey),ncol=len(labels),frameon=False,fontsize=11.2)
def rateplots(df):
    fig,ax=plt.subplots(2,2,figsize=(13.5,7.35));fig.subplots_adjust(left=.063,right=.985,wspace=.18,hspace=.41,bottom=.064,top=.858)
    countlegend(fig,other='Generating value')
    rng=np.random.default_rng(8149)
    for k,(a,q) in enumerate(zip(ax.flat,products)):
        a.grid(axis='y',color=grid,linewidth=.8)
        a.set_title('ABCD'[k]+'    '+roles[k]+'    '+symbols[k])
        a.set_xticks(np.arange(4),names);a.set_xlim(-.49,3.49)
        a.set_ylim(-.046*df[q].max(),df[q].max()*1.095)
        a.yaxis.set_major_locator(MaxNLocator(6))
        for i,g in enumerate(names):
            vals=df[df.generator==g];true=vals['true_'+q].iloc[0]
            a.plot([i-.34,i+.34],[true,true],color=navy,ls='--',lw=1,alpha=.72)
            for s,(n,col) in enumerate(zip(counts,tint)):
                z=vals[vals.n==n][q].values;xx=i+(s-.5)*.356
                a.scatter(xx+rng.uniform(-.135,.135,len(z)),z,c=col,s=15,alpha=.39,edgecolor='none')
                p=np.percentile(z,[25,50,75])
                a.plot([xx,xx],[p[0],p[2]],c=col,lw=4,solid_capstyle='round')
                a.plot([xx-.087,xx+.087],[p[1],p[1]],c='white',lw=5,zorder=4)
                a.plot([xx-.087,xx+.087],[p[1],p[1]],c=col,lw=2.6,zorder=5)
            a.scatter(i,true,marker='D',c=navy,ec='white',s=56,lw=.8,zorder=6)
    save(fig,'rates')
def draw_profiles(mode,n):
    vals=cd('likelihood_profiles');fig,ax=plt.subplots(2,2,figsize=(13.5,7.35))
    fig.subplots_adjust(left=.058,right=.982,wspace=.16,hspace=.43,bottom=.065,top=.853)
    fig.legend(handles=[Line2D([],[],c=col,lw=2,marker='o',ms=5,label=g) for col,g in zip(palette,names)]+
               [Line2D([],[],ls='--',c='#7A4B40',lw=1.5,label='Nominal 95% cutoff')],
               fontsize=11,loc='upper center',bbox_to_anchor=(.5,1.005),frameon=False,ncol=5)
    for k,(a,q) in enumerate(zip(ax.flat,products)):
        a.set_title('ABCD'[k]+'    '+roles[k]+'    '+symbols[k])
        a.axhspan(0,CUT,color='#EDF6F4',zorder=-4)
        a.axhline(CUT,c='#7A4B40',ls='--',lw=1.25,zorder=1)
        a.axhline(0,color='#9EB3C0',lw=.8)
        a.set_ylim(-.74,11.0);a.set_yticks([0,2,4,6,8,10])
        a.grid(axis='y',color=grid,linewidth=.65);a.margins(x=.035)
        if k%2==0:a.set_ylabel('Change in deviance')
        for g,c in zip(names,palette):
            f=vals[(vals['mode']==mode)&(vals['rate']==q)&(vals.generator==g)&(vals.n==n)].sort_values('product')
            x=f['product'].values;y=f['delta'].values
            a.plot(x,y,c=c,lw=1.7,marker='o',ms=3.9,alpha=.92)
            for idx in np.where(y>10.9)[0]:a.plot(x[idx],10.7,marker='^',ms=4,c=c,alpha=.75)
            for idx in np.where(y<-.74)[0]:a.plot(x[idx],-.5,marker='v',ms=4,c=c,alpha=.8)
            j=np.argmin(abs(x-f.truth.iloc[0]));a.scatter([x[j]],[min(10.65,max(-.49,y[j]))],c=c,marker='D',s=38,ec='white',lw=.65,zorder=5)
    save(fig,mode+str(n))
def correlations():
    Z=cd('correlations');f=Z[Z['subset']=='all']
    fig,axs=plt.subplots(2,5,figsize=(13.5,5.75));fig.subplots_adjust(left=.061,bottom=.095,right=.99,top=.876,wspace=.2,hspace=.28)
    cm=LinearSegmentedColormap.from_list('div',['#AF491C','#FCF9F4','#00746F'])
    for k,n in enumerate(counts):
        for i,g in enumerate(names+['pooled']):
            a=axs[k,i];m=np.eye(4);z=f[(f.n==n)&(f.generator==g)]
            for _,r in z.iterrows():
                j=products.index(r['first']);l=products.index(r['second']);m[j,l]=m[l,j]=r.pearson
            a.imshow(m,cmap=cm,vmin=-1,vmax=1)
            for j in range(4):
                for l in range(4):
                    a.text(l,j,'1' if j==l else f'{m[j,l]:.2f}'.replace('-','−'),ha='center',va='center',fontsize=8.8,fontweight='bold' if j==l else None,color='white' if abs(m[j,l])>.63 else navy)
            a.set_xticks(range(4),['Qμ','QD','Mμ','MD'],fontsize=9)
            if i==0:a.set_yticks(range(4),['Qμ','QD','Mμ','MD'],fontsize=9);a.set_ylabel('n = '+format(n,','),fontsize=12,weight='bold')
            else:a.set_yticks([])
            if k==0:a.set_title(g if g!='pooled' else 'Within groups',loc='center',fontsize=12)
    save(fig,'corr')
def transfer_plots():
    u=cd('uncertainty');u=u[(u['subset']=='all')&(u.generator!='pooled')]
    for mode in ['acc','effect']:
        fig,axes=plt.subplots(1,4,figsize=(13.45,5.7))
        fig.subplots_adjust(top=.805,bottom=.16,left=.097,right=.98,wspace=.10)
        countlegend(fig,other='Generating model')
        use=keys[:6] if mode=='acc' else keys[6:]
        labs=outcomes[:6] if mode=='acc' else outcomes[6:]
        z=u[u.outcome.isin(use)]
        lo=np.floor(min(z.q025.min(),z.truth.min())/5)*5;hi=np.ceil(max(z.q975.max(),z.truth.max())/5)*5
        for i,(g,a) in enumerate(zip(names,axes)):
            a.set_title(g,loc='center')
            a.set_xlim(lo-.9,hi+1.1);a.set_ylim(-.55,len(use)-.45);a.invert_yaxis()
            a.set_yticks(range(len(use)),labs if i==0 else ['']*len(use))
            a.xaxis.set_major_locator(MaxNLocator(5))
            a.grid(axis='x',color=grid,linewidth=.75)
            if mode=='effect':a.axvline(0,lw=1.3,c='#97AAB4')
            if i==0:a.set_ylabel('Pulse order (%)' if mode=='acc' else 'Coherence pair (%)')
            for j,q in enumerate(use):
                if j%2==1:a.axhspan(j-.5,j+.5,color='#F5F8FA',zorder=-5)
                for k,(n,col) in enumerate(zip(counts,tint)):
                    r=z[(z.outcome==q)&(z.n==n)&(z.generator==g)].iloc[0]
                    y=j+(k-.5)*(.35 if mode=='acc' else .28)
                    a.plot([r.q025,r.q975],[y,y],lw=3.4,c=col,solid_capstyle='round')
                    a.scatter(r['median'],y,s=52,c=col,ec='white',lw=.8,zorder=4)
                a.scatter(r.truth,j,c=navy,s=58,marker='D',ec='white',lw=.8,zorder=4)
        fig.text(.53,.04,'Predicted accuracy (%)' if mode=='acc' else 'Recency (percentage points)',ha='center',fontsize=12,color=ink)
        save(fig,mode)
def make():
    d=cd('replicates')
    rateplots(d)
    for mode,n in [('expected',3500),('replicate0',350),('replicate0',3500)]:draw_profiles(mode,n)
    correlations();transfer_plots()
if __name__=='__main__':make()
