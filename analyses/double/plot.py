"""Generate the figure from the order-specific accuracy and contrast table."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
ROOT=Path(__file__).resolve().parent
d=np.loadtxt(ROOT/'pair_comparison.csv',delimiter=',',skiprows=1)
assert d.shape==(3,8)
for i in [2,5]:np.testing.assert_allclose(d[:,i]-d[:,i+1],d[:,i+2])
dark='#142E45';ink='#263F54'; soft='#536B7D'; grid='#DFE7EC'
ws='#087873';sw='#D58136';mod='#254E72';obs='#9A4663'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'text.color':dark,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'axes.labelcolor':ink})
fig=plt.figure(figsize=(12.2,8.35),facecolor='white')
def rule(y):
    fig.add_artist(Line2D([.045,.965],[y,y],color=grid,linewidth=1,transform=fig.transFigure))
fig.text(.045,.939,'Double-pulse accuracy and recency',size=21,weight='bold')
fig.text(.046,.898,'Two 120 ms pulses   ·   41 states   ·   Parameters fixed from the single-pulse fit',color=soft,size=11.6)
fig.legend(handles=[Patch(facecolor=ws,label='Weak → strong'),Patch(facecolor=sw,label='Strong → weak')],
           loc='upper right',bbox_to_anchor=(.963,.965),borderaxespad=0,frameon=False,fontsize=11.4,handlelength=1.2,labelspacing=.65)
rule(.87)
labels=[f'{w:g} / {s:g}' for w,s in d[:,:2]]
xx=np.arange(3)
for idx,(xleft,col,ttl,sub) in enumerate([(.095,2,'A    Model prediction','0 ms gap'),(.565,5,'B    Kiani et al. (2013), Fig. 3','Pooled across 0, 120, 360 and 1,080 ms gaps')]):
    ax=fig.add_axes([xleft,.524,.396,.247])
    fig.text(xleft,.823,ttl,size=14,weight='bold')
    fig.text(xleft,.789,sub,size=10.6,color=soft)
    ax.set_ylim(50,90);ax.set_xlim(-.54,2.54)
    ax.set_yticks([50,60,70,80,90]);ax.set_xticks(xx,labels)
    ax.tick_params(length=0,pad=7,labelsize=10.7)
    ax.grid(axis='y',color=grid,lw=.8);ax.set_axisbelow(True)
    ax.axhline(50,color='#94A8B5',lw=1.6)
    if idx==0:ax.set_ylabel('Accuracy (%)',labelpad=9,fontsize=11.4)
    for k,color in enumerate([ws,sw]):
        xpos=xx+(k-.5)*.394
        vals=d[:,col+k]
        ax.bar(xpos,vals-50,bottom=50,width=.362,color=color)
        for x,y in zip(xpos,vals):
            ax.text(x,y+.9,f'{y:.2f}',ha='center',va='bottom',fontsize=10.4,color=dark,weight='medium')
    ax.set_xlabel('Coherence pair (%)',labelpad=8,fontsize=10.7)
rule(.44)
fig.text(.045,.394,'C    Recency by coherence pair',fontsize=14,weight='bold')
fig.text(.046,.359,'Weak → strong minus strong → weak, in percentage points',color=soft,fontsize=10.8)
fig.legend(handles=[Line2D([],[],marker='o',ms=8.5,ls='',mfc=mod,mec=mod,label='Model, 0 ms'),
                    Line2D([],[],marker='D',ms=7.6,ls='',mfc=obs,mec=obs,label='Kiani, pooled gaps')],
           loc='upper right',bbox_to_anchor=(.965,.412),ncol=2,frameon=False,borderaxespad=0,fontsize=10.8,handlelength=1.15,columnspacing=1.4)
ax=fig.add_axes([.16,.128,.795,.206])
ax.set_xlim(-5,15);ax.set_ylim(-.48,2.48);ax.set_yticks([2,1,0],labels)
ax.tick_params(length=0,pad=9)
ax.set_xticks(np.arange(-4,15,2))
ax.set_ylabel('Pair (%)',labelpad=10,fontsize=11)
ax.grid(axis='x',color=grid,lw=.7)
ax.set_axisbelow(True)
ax.axvline(0,lw=1.3,color='#637B8B')
for i,row in enumerate(d):
    y=2-i
    ax.plot([row[4],row[7]],[y,y],lw=2.3,color='#B8C8D1',solid_capstyle='round',zorder=1)
    for v,color,m,offset in [(row[4],mod,'o',10),(row[7],obs,'D',-10)]:
        ax.scatter(v,y,s=92 if m=='o' else 72,c=color,marker=m,edgecolors='white',linewidths=1,zorder=3)
        ax.annotate(f'{v:+.2f}'.replace('-','−'),xy=(v,y),xytext=(offset,0),textcoords='offset points',ha='left' if offset>0 else 'right',va='center',size=11,color=color,weight='bold',bbox=dict(facecolor='white',pad=.3,edgecolor='none'))
rule(.074)
fig.text(.045,.033,'Positive values favor the stronger pulse second. Observed accuracies are approximate values digitized from the published bars.',size=10.4,color=soft)
fig.savefig(ROOT/'Kiani_Double_Pulse_0ms.png',dpi=215)
fig.savefig(ROOT/'Kiani_Double_Pulse_0ms.pdf')
