"""Static comparison derived entirely from the already frozen results."""
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
from compare import observed,O,D,S
import json
from pathlib import Path
df=pd.read_csv('candidates.csv',float_precision='round_trip')
ids=json.load(open('picks.json'))
examples=json.load(open('examples.json'))
pick=examples['middle']
a=df.iloc[0]; b=df.set_index('id').loc[pick]
ys,yo,yd=observed()
ink='#162C43';muted='#465D71';grid='#DFE7EB';c0='#24384E';c1='#BE591E';c2='#007D79'
colors=[c0,c1,c2]
plt.rcParams.update({'font.family':'DejaVu Sans','axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'axes.spines.bottom':False,'axes.titleweight':'bold',
                     'font.size':10.2,'axes.titlesize':13.5,'axes.labelcolor':muted,'text.color':ink,
                     'xtick.color':muted,'ytick.color':muted,'pdf.fonttype':42})
fig=plt.figure(figsize=(14,9.55),facecolor='white')
gs=fig.add_gridspec(2,2,left=.064,right=.973,bottom=.124,top=.794,hspace=.58,wspace=.19,width_ratios=[1.06,1])
fig.text(.032,.952,'The 3.2/12.8% effect matches, but the weakest pair still shows recency',fontsize=19.5,weight=700)
fig.text(.033,.913,'41 states   /   120 ms per pulse   /   zero model gap   /   all five parameters free in the single-pulse refit',color=muted,fontsize=12)
labs=['Kiani, pooled gaps', 'Original frozen fit',f'{pick}, exploratory · selected for the 3.2 / 12.8 effect']
markers=['o','s','D']
handles=[Line2D([],[],marker=m,ls='none',mfc=c,mec=c,markersize=7,label=t) for c,m,t in zip(colors,markers,labs)]
fig.legend(handles=handles,ncols=3,loc='upper left',bbox_to_anchor=(.026,.897),frameon=False,fontsize=11.4,columnspacing=2,handletextpad=.22)
def panel(i,j,title):
    ax=fig.add_subplot(gs[i,j]);ax.set_axisbelow(True);ax.grid(axis='y',color=grid,linewidth=.8)
    ax.tick_params(length=0,pad=6)
    ax.set_title(title,loc='left',pad=14)
    return ax
p=panel(0,0,'A    Accuracy by pulse order (%)')
for i in [0,2,4]: 
    if i==2:p.axvspan(i-.5,i+1.5,color='#F4F7F9',zorder=-2)
for k,(x,c,m) in enumerate(zip([yo,a[O],b[O]],colors,markers)):
    for i in [0,2,4]:
        p.plot(np.array([i,i+1])+.065*(k-1),np.asarray(x,float)[i:i+2],color=c,marker=m,
               lw=1.65,ms=7.8,mec='white',mew=.75,zorder=3+k)
p.set_xticks(range(6),[x.replace('_','→') for x in O],fontsize=9.6)
p.set_xlim(-.48,5.48);p.set_ylim(58,87);p.set_yticks(range(60,86,5))
p.set_xlabel('First → second coherence (%)',labelpad=9)
p=panel(0,1,'B    Recency by coherence pair (pp)')
for k,(x,c) in enumerate(zip([yd,a[D],b[D]],colors)):
    y=np.array(x,float)
    bars=p.bar(np.arange(3)+.265*(k-1),y,width=.24,color=c,zorder=2)
    for r,val in zip(bars,y):
        p.text(r.get_x()+r.get_width()/2,val+(.33 if val>=0 else -.28),f'{val:+.2f}'.replace('-','−'),
               color=c,fontsize=9.1,weight='bold',ha='center',va='bottom' if val>=0 else 'top')
p.axhline(0,color='#879CAB',lw=1)
p.set_xticks([0,1,2],['3.2 / 6.4','3.2 / 12.8','6.4 / 12.8'])
p.set_xlim(-.53,2.53);p.set_ylim(-4.65,14.4);p.set_yticks([-3,0,3,6,9,12])
p.set_xlabel('Weak → strong minus strong → weak',labelpad=9)
p=panel(1,0,'C    Single-pulse error at each coherence (pp)')
p.axhline(0,color='#879CAB',lw=1)
for k,(x,c,m) in enumerate(zip([a,b],colors[1:],markers[1:])):
    v=np.asarray(x[S],float)-ys
    p.bar(np.arange(5)+.36*(k-.5),v,color=c,width=.32)
    for j,diff in enumerate(v):
        p.text(j+.36*(k-.5),diff+(.23 if diff>=0 else -.22),f'{diff:+.1f}'.replace('-','−'),ha='center',
             va='bottom' if diff>=0 else 'top',color=c,weight='bold',fontsize=9.6)
p.set_xticks(np.arange(5),[x.split('_')[1]+'%' for x in S]);p.set_xlim(-.55,4.55)
mn=min(-5,min(np.array(b[S],float)-ys))
p.set_ylim(mn-1.6,max(6.5,max(np.array(b[S],float)-ys)+1.4));p.yaxis.set_major_locator(MultipleLocator(2))
p.set_xlabel('Model minus Kiani, single-pulse data',labelpad=9)
p=panel(1,1,'D    RMSE across the three order effects (pp)')
show=df[(df.rmse<=5)&(df.max5)&(df.id!='BASE')]
p.scatter(show.rmse,show.effect_RMSE,c='#7693A6',alpha=.29,s=8,edgecolor='none',rasterized=True)
for x,c,m,t,dx,dy in [(a,c1,'s','Baseline',9,0),(b,c2,'D',pick,13,-24),
    (df.set_index('id').loc[ids['primary']],'#654E98','o',ids['primary'],-14,-13),
    (df.set_index('id').loc[examples['primacy']],'#204D75','^',examples['primacy'],12,-20)]:
    p.scatter([x.rmse],[x.effect_RMSE],c=c,marker=m,s=88,ec='white',lw=1.1,zorder=4)
    p.annotate(t,(x.rmse,x.effect_RMSE),xytext=(dx,dy),ha='left' if dx>0 else 'right',arrowprops=dict(arrowstyle='-',lw=1,color=c,shrinkB=6) if dy else None,textcoords='offset points',color=c,fontsize=10.4,weight=700,va='center',bbox=dict(facecolor='white',edgecolor='none',alpha=.87,pad=1.6))
p.set_xlim(min(2.75,show.rmse.min()-.08),5.03);p.set_ylim(0,max(a.effect_RMSE,show.effect_RMSE.max())+.7)
p.set_xlabel('Single-pulse RMSE (pp)',labelpad=9)
fig.text(.033,.049,'D   Gray dots show all 5,927 alternatives with single RMSE ≤ 5 pp and every order within 5 pp. Lower values on both axes indicate smaller errors.',fontsize=10.1,color=muted)
fig.text(.033,.023,'Kiani et al. (2013), Figs. 2A and 3. Double-pulse observations pool 0, 120, 360 and 1080 ms gaps. Only the original fit is the independent baseline.',fontsize=10.1,color=muted)
fig.savefig('Kiani_Tradeoff.png',dpi=180)
fig.savefig('Kiani_Tradeoff.pdf',dpi=240)
fig.savefig('preview.png',dpi=95)
