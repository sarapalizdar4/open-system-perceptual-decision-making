"""Three-panel paired bars and order contrasts using only archived or frozen outputs."""
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.backends.backend_pdf import PdfPages
ROOT=Path(__file__).resolve().parent
def read(name):return np.loadtxt(ROOT/name,delimiter=',',skiprows=1)
orders=read('orders.csv')
d=read('recency.csv')
assert d.shape==(3,6) and orders.shape==(6,6)
np.testing.assert_allclose(orders[::2,2:]-orders[1::2,2:],d[:,2:],atol=1.e-12)
dark='#142E45';ink='#263F54'; soft='#536B7D'; grid='#DFE7EC'
ws='#087873';sw='#D58136';mod='#254E72';obs='#9A4663'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,'text.color':dark,'xtick.color':ink,'ytick.color':ink,'pdf.fonttype':42,'axes.labelcolor':ink})
labels=[f'{w:g} / {s:g}' for w,s in d[:,:2]]
xx=np.arange(3)
style={2:(obs,'D','Kiani, pooled gaps'),3:('#373F49','s','H = 0'),4:(mod,'o','Original full model'),5:(ws,'^','C00327, exploratory')}
def draw(col,compare=False):
    fig=plt.figure(figsize=(12.4,8.7),facecolor='white')
    def rule(y):
        fig.add_artist(Line2D([.045,.965],[y,y],color=grid,linewidth=1,transform=fig.transFigure))
    fig.text(.045,.939,{3:'Hamiltonian ablation and pulse order',4:'Original full model and pulse order',5:'Exploratory C00327 and pulse order'}[col],size=21,weight='bold')
    fig.text(.046,.898,'Two 120 ms pulses   ·   41 states   ·   Zero gap for every model prediction',color=soft,size=11.6)
    fig.legend(handles=[Patch(facecolor=ws,label='Weak → strong'),Patch(facecolor=sw,label='Strong → weak')],
           loc='upper right',bbox_to_anchor=(.963,.965),borderaxespad=0,frameon=False,fontsize=11.4,handlelength=1.2,labelspacing=.65)
    rule(.87)
    model_title={3:'A    Classical prediction, H = 0',4:'A    Original full model',5:'A    Exploratory C00327'}[col]
    model_sub={3:'Two effective rates refitted to single pulses only',4:'Independent baseline from the single-pulse fit',5:'Selected after comparing double-pulse predictions'}[col]
    for idx,(xleft,j,ttl,sub) in enumerate([(.095,col,model_title,model_sub),(.565,2,'B    Kiani et al. (2013), Fig. 3','Pooled across 0, 120, 360 and 1,080 ms gaps')]):
        ax=fig.add_axes([xleft,.524,.396,.247])
        fig.text(xleft,.823,ttl,size=14,weight='bold')
        fig.text(xleft,.789,sub,size=10.6,color=soft)
        ax.set_ylim(50,91);ax.set_xlim(-.54,2.54)
        ax.set_yticks([50,60,70,80,90]);ax.set_xticks(xx,labels)
        ax.tick_params(length=0,pad=7,labelsize=10.7)
        ax.grid(axis='y',color=grid,lw=.8);ax.set_axisbelow(True)
        ax.axhline(50,color='#94A8B5',lw=1.6)
        if idx==0:ax.set_ylabel('Accuracy (%)',labelpad=9,fontsize=11.4)
        for k,color in enumerate([ws,sw]):
            xpos=xx+(k-.5)*.394
            vals=orders[k::2,j]
            ax.bar(xpos,vals-50,bottom=50,width=.362,color=color)
            for x,y in zip(xpos,vals):
                ax.text(x,y+.9,f'{y:.2f}',ha='center',va='bottom',fontsize=10.4,color=dark,weight='medium')
        ax.set_xlabel('Coherence pair (%)',labelpad=8,fontsize=10.7)
    rule(.44)
    fig.text(.045,.395,'C    Recency by coherence pair',fontsize=14,weight='bold')
    fig.text(.046,.361,'Weak → strong minus strong → weak, in percentage points',color=soft,fontsize=10.7)
    items=[3,4,5,2] if compare else [col,2]
    fig.legend(handles=[Line2D([],[],marker=style[j][1],ms=8.5,ls='',mfc=style[j][0],mec=style[j][0],label=style[j][2]) for j in items],
               loc='upper right',bbox_to_anchor=(.966,.417),ncol=2,frameon=False,borderaxespad=0,fontsize=10.4,handlelength=1.15,columnspacing=1.4)
    ax=fig.add_axes([.16,.128,.795,.206])
    ax.set_xlim(-5,15);ax.set_ylim(-.5,2.5);ax.set_yticks([2,1,0],labels)
    ax.tick_params(length=0,pad=9)
    ax.set_xticks(np.arange(-4,15,2))
    ax.set_ylabel('Pair (%)',labelpad=10,fontsize=11)
    ax.grid(axis='x',color=grid,lw=.7)
    ax.set_axisbelow(True)
    ax.axvline(0,lw=1.3,color='#637B8B')
    def dot(j,y,offset):
        color,m,_=style[j]
        v=row[j]
        ax.scatter(v,y,s=83 if m!='^' else 104,c=color,marker=m,edgecolors='white',linewidths=1,zorder=3)
        label=f'{v:+.2f}'.replace('-','−') if j!=3 else f'{v:.2f}'
        ax.annotate(label,xy=(v,y),xytext=(offset,0),textcoords='offset points',ha='left' if offset>0 else 'right',va='center',size=10.5,color=color,weight='bold',bbox=dict(facecolor='white',pad=.3,edgecolor='none'))
    for i,row in enumerate(d):
        y=2-i
        if compare:
            if i==1:ax.axhspan(.5,1.5,color='#F4F7F9',zorder=-3)
            for j,k,h in [(2,4,y+.17),(3,5,y-.17)]:
                ax.plot([row[j],row[k]],[h,h],lw=1.9,color='#BDCCD6',solid_capstyle='round',zorder=1)
                dot(j,h,-10);dot(k,h,10)
        else:
            ax.plot([row[col],row[2]],[y,y],lw=2.3,color='#B8C8D1',solid_capstyle='round',zorder=1)
            dot(col,y,10 if row[col]>=row[2] else -10)
            dot(2,y,-10 if row[col]>=row[2] else 10)
    rule(.074)
    msg='Positive values favor the stronger pulse second. Kiani’s accuracies were digitized from the published bars.'
    if compare:msg='The largest measured order difference with H = 0 was 1.11 × 10⁻¹⁴ pp. Kiani’s accuracies were digitized from the published bars.'
    fig.text(.045,.033,msg,size=10.1,color=soft)
    return fig
if __name__=='__main__':
    with PdfPages('Kiani_H0_Comparison.pdf') as pdf:
        for i,k in enumerate([3,3,4,5]):
            fig=draw(k,i==0)
            if i==0:
                fig.savefig('Kiani_H0_Comparison.png',dpi=215)
                fig.savefig('preview.png',dpi=95)
            pdf.savefig(fig)
            plt.close(fig)
