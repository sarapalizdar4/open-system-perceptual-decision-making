"""Three-panel paired-order plots with an explicitly separate exploratory page."""
import argparse, csv
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.backends.backend_pdf import PdfPages
from model import HERE

NAVY='#142E45'; INK='#263F54'; SOFT='#496176'; GRID='#DAE4EA'
WS='#087873'; SW='#D58136'; OBS='#9A4663'; MK='#155F63'; BASE='#244C88'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,
    'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
    'text.color':NAVY,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'axes.labelcolor':INK})
def draw(src,k):
    orders=np.loadtxt(src/'orders.csv',delimiter=',',skiprows=1)
    contrasts=np.loadtxt(src/'recency.csv',delimiter=',',skiprows=1)
    with (src/'metrics.csv').open() as fp:
        rmse=[float(r['double_RMSE_pp']) for r in csv.DictReader(fp)]
    np.testing.assert_allclose(orders[::2,2:]-orders[1::2,2:],contrasts[:,2:])
    fig=plt.figure(figsize=(12.5,8.85),facecolor='white')
    def rule(y):
        fig.add_artist(Line2D([.044,.963],[y,y],color=GRID,linewidth=1,transform=fig.transFigure))
    title={3:'Pulse order and classical relaxation',4:'Original full model and pulse order',5:'C00327   /   Exploratory comparison'}[k]
    subtitle='41 states   ·   Two 120 ms pulses   ·   Single-pulse fit frozen before prediction'
    if k==5:subtitle='Selected after comparing double-pulse results   ·   Excluded from the independent comparison'
    fig.text(.044,.938,title,size=21,weight='bold')
    fig.text(.045,.897,subtitle,color=SOFT,size=11.3)
    fig.legend(handles=[Patch(facecolor=WS,label='Weak → strong'),Patch(facecolor=SW,label='Strong → weak')],
        loc='upper right',bbox_to_anchor=(.963,.965),borderaxespad=0,frameon=False,fontsize=11.5,handlelength=1.2,labelspacing=.65)
    rule(.866)
    labels=[f'{w:g} / {s:g}' for w,s in contrasts[:,:2]]
    names={3:'Classical Markov model',4:'Original full model (BASE)',5:'C00327 (exploratory)'}
    for idx,(left,col,ttl,sub) in enumerate([(.095,k,'A    '+names[k],f'Zero gap    ·    Six-order RMSE {rmse[k-3]:.2f} pp'),
          (.561,2,'B    Kiani et al. (2013), Fig. 3','Pooled across gaps of 0, 120, 360 and 1,080 ms')]):
        ax=fig.add_axes([left,.525,.398,.247])
        fig.text(left,.82,ttl,size=14,weight='bold')
        fig.text(left,.788,sub,size=10.6,color=SOFT)
        ax.set_ylim(50,101);ax.set_xlim(-.54,2.54)
        ax.set_yticks([50,60,70,80,90,100]);ax.set_xticks(np.arange(3),labels)
        ax.tick_params(length=0,pad=7,labelsize=10.6)
        ax.grid(axis='y',color=GRID,lw=.8);ax.set_axisbelow(True)
        ax.axhline(50,color='#94A8B5',lw=1.5)
        if idx==0:ax.set_ylabel('Accuracy (%)',labelpad=9,fontsize=11.4)
        for h,color in enumerate([WS,SW]):
            x=np.arange(3)+(h-.5)*.394
            vals=orders[h::2,col]
            ax.bar(x,vals-50,bottom=50,width=.362,color=color)
            for u,v in zip(x,vals):
                ax.text(u,v+.86,f'{v:.2f}',ha='center',va='bottom',fontsize=10.3,color=NAVY)
        ax.set_xlabel('Coherence pair (%)',labelpad=8,fontsize=10.7)
    rule(.439)
    fig.text(.044,.397,'C    Recency by coherence pair',fontsize=14,weight='bold')
    fig.text(.045,.362,'Weak → strong minus strong → weak, in percentage points',color=SOFT,fontsize=10.6)
    styles={2:(OBS,'D','Kiani, pooled'),3:(MK,'s','Markov'),4:(BASE,'o','BASE'),5:('#715093','^','C00327, exploratory')}
    items=[2,4,3] if k==3 else [2,k]
    fig.legend(handles=[Line2D([],[],marker=styles[i][1],ms=8,ls='',mfc=styles[i][0],mec=styles[i][0],label=styles[i][2]) for i in items],
         loc='upper right',bbox_to_anchor=(.966,.416),ncol=len(items),frameon=False,borderaxespad=0,fontsize=10.6,handlelength=1.1,columnspacing=1.5)
    ax=fig.add_axes([.16,.124,.792,.216])
    ax.set_xlim(-5,16);ax.set_ylim(-.5,2.5);ax.set_yticks([2,1,0],labels)
    ax.tick_params(length=0,pad=9,labelsize=10.7)
    ax.set_xticks(np.arange(-4,17,2))
    ax.set_ylabel('Pair (%)',labelpad=10,fontsize=11)
    ax.set_axisbelow(True)
    ax.axhspan(.5,1.5,color='#F2F6F8',zorder=-3)
    ax.grid(axis='x',color=GRID,lw=.7)
    ax.axvline(0,lw=1.25,color='#657F92')
    for i,row in enumerate(contrasts):
        y=2-i
        for a,b in [(2,4),(2,3)] if k==3 else [(2,k)]:
            if k==3:
                yy=y+(.17 if b==4 else -.17)
                ax.plot([row[a],row[b]],[y,yy],color='#B9CAD2',lw=1.6,zorder=1)
            else:
                ax.plot([row[a],row[b]],[y,y],color='#B9CAD2',lw=1.6,zorder=1)
        for j in items:
            color,marker,_=styles[j]
            ypos=y+({2:0,4:.17,3:-.17}[j] if k==3 else 0)
            side=-1 if j==2 else 1
            if k==5 and row[5]<row[2]:
                side=-1 if j==5 else 1
                if abs(row[5]-row[2])<.25:ypos=y+(.13 if j==2 else -.13)
            ax.scatter(row[j],ypos,s=78,marker=marker,color=color,edgecolor='white',linewidth=1,zorder=3)
            ax.annotate(f'{row[j]:+.2f}'.replace('-','−'),xy=(row[j],ypos),xytext=(side*9,0),
                textcoords='offset points',ha='left' if side>0 else 'right',va='center',color=color,size=10.1,weight='bold')
    rule(.071)
    foot=f'Six-order RMSE    ·    BASE {rmse[1]:.2f} pp    /    Markov {rmse[0]:.2f} pp       |       Kiani’s published group means were digitized from Fig. 3.'
    if k==5:foot='C00327 was highlighted for its 3.2% / 12.8% contrast. Its descriptive accuracy score includes the conditions used for selection.'
    fig.text(.044,.030,foot,size=10.35,color=SOFT)
    return fig

def figures(src,out):
    out.mkdir(exist_ok=True,parents=True)
    with PdfPages(out/'Kiani_Markov_Comparison.pdf',metadata={'Title':'Frozen Markov comparator and pulse order','CreationDate':None,'ModDate':None}) as pdf:
        for i in [3,4,5]:
            fig=draw(src,i)
            if i==3:fig.savefig(out/'Kiani_Markov_Comparison.png',dpi=215)
            pdf.savefig(fig)
            plt.close(fig)
if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('output',type=Path)
    opt=a.parse_args()
    figures(HERE/'results',opt.output)
