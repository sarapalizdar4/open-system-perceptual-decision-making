"""Plot observations and the fitted single-pulse model, evaluated directly along the line."""
from model import C,Y,fitp
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter,NullLocator
import json,numpy as np
res=json.load(open('summary.json'))
t=res['selected_run']['theta']
yhat=fitp(t);error=(yhat-Y)*100
xx=np.geomspace(3.2,51.2,241)
yy=100*fitp(t,xx)
np.savetxt("curve.csv",np.column_stack((xx,yy)),delimiter=",",header="coherence_pct,fitted_accuracy_pct",comments="")
assert np.max(abs(yy[::60]-100*yhat))<1e-8
navy='#122A42';blue='#097274';orange='#BE4A20';muted='#445D70';line='#DBE4E9';light='#F3F7F9'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.labelcolor':navy,'text.color':navy,'xtick.color':muted,'ytick.color':muted,'pdf.fonttype':42,'axes.spines.left':False,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.bottom':False,'axes.unicode_minus':True})
fig=plt.figure(figsize=(9.2,7.15),facecolor='white')
a=fig.add_axes([.131,.381,.822,.437]); b=fig.add_axes([.131,.16,.822,.168])
for ax in [a,b]:
    ax.set_xscale('log',base=2)
    ax.set_xlim(3.2/1.14,51.2*1.14)
    ax.xaxis.set_major_locator(FixedLocator(C));ax.xaxis.set_major_formatter(FixedFormatter([f'{x:g}' for x in C]))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(length=0,pad=8)
    ax.grid(axis='y',color=line,lw=.8)
    ax.set_axisbelow(True)
    ax.grid(axis='x',color='#EBF0F3',lw=.8,zorder=-10)
a.tick_params(labelbottom=False); a.set_ylim(49,103.0);a.set_yticks(range(50,101,10))
a.set_ylabel('Accuracy (%)',labelpad=12,fontsize=12)
a.plot(xx,yy,color=blue,lw=2.5,solid_capstyle='round',label='Fitted open system',zorder=3)
a.scatter(C,yhat*100,s=69,ec=blue,linewidth=1.8,fc='white',zorder=4,marker='o')
a.scatter(C,Y*100,s=41,ec='white',linewidth=.7,fc=orange,marker='D',zorder=6,label='Kiani et al. (2013)')
handles,labels=a.get_legend_handles_labels()
a.legend(handles[::-1],labels[::-1],ncol=1,loc='upper left',bbox_to_anchor=(.06,.93),borderaxespad=0,frameon=True,framealpha=1,edgecolor="none",facecolor="white",fontsize=11,handlelength=2.1,labelspacing=.6)
b.set_facecolor(light)
b.set_ylim(-7.7,7.7);b.set_yticks([-4,0,4],['−4','0','+4'])
b.set_ylabel('Fit − data\n(pp)',labelpad=12)
b.axhline(0,color='#8295A2',lw=1)
for x,r in zip(C,error):
    b.vlines(x,0,r,lw=2.0,color=blue)
    b.scatter([x],[r],s=30,fc=blue,ec='white',lw=.65,zorder=3)
    b.annotate(f'{r:+.2f}'.replace('-','−'),(x,r),xytext=(0,5 if r>0 else -6),textcoords='offset points',ha='center',va='bottom' if r>0 else 'top',color=navy,fontsize=10.3,weight='medium')
b.set_xlabel('Motion coherence (%)',labelpad=8,fontsize=12)
fig.text(.046,.94,'Single-pulse fit to Kiani’s data',fontsize=20,weight='bold',ha='left')
m=res['metrics']
fig.text(.047,.888,'41 states   /   120 ms   /   Five observed means',fontsize=11,color=muted)
fig.text(.953,.888,f"RMSE  {m['RMSE_pp']:.2f} pp     MAE  {m['MAE_pp']:.2f} pp",fontsize=11.3,weight='bold',ha='right',color=blue)
fig.add_artist(plt.Line2D([.047,.953],[.86,.86],lw=1,color=line,transform=fig.transFigure))
fig.text(.046,.026,'Data digitized from Kiani et al. (2013), Fig. 2A.    Coherence is on a log₂ scale.    pp = percentage points.',color=muted,fontsize=9.1)
fig.savefig('Kiani_41state_120ms.png',dpi=240)
fig.savefig('Kiani_41state_120ms.pdf')
