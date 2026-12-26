"""Draw the two central comparisons from saved results, without regenerating data."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np

root=Path(__file__).resolve().parent/'results'
def data(name):
    with (root/(name+'.csv')).open() as f:return list(csv.DictReader(f))

navy='#122F46'
gray='#4B6272'
teal='#00796B'
red='#B74C31'
blue='#325E9D'
grid='#DAE2E8'
plt.rcParams.update({'text.color':navy,'font.size':11,'axes.labelcolor':gray,'xtick.color':gray,
 'ytick.color':gray,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,
 'axes.spines.left':False,'axes.spines.bottom':False,'axes.axisbelow':True})
fig=plt.figure(figsize=(15,7.05),dpi=155,facecolor='white')
fig.text(.056,.934,'Selecting trustworthy sites in a stream of related copies',weight='bold',fontsize=22)
fig.text(.056,.88,'Synthetic four-state trees     /     1,000 sites per stream     /     8 retained groups     /     32 shared-column draws',color=gray,fontsize=12)
fig.add_artist(plt.Line2D([.056,.956],[.842,.842],color=grid,lw=1))
fig.text(.056,.779,'Deep drift',weight='bold',fontsize=16)
fig.text(.056,.735,'True-tree expected error across 2,048 held-out streams',color=gray,fontsize=11.5)
fig.text(.577,.779,'95% of samples from one founder',weight='bold',fontsize=16)
fig.text(.577,.735,'Observed errors on the original 128,000 sites',color=gray,fontsize=11.5)
ax=fig.add_axes([.094,.205,.401,.438])
ax.tick_params(length=0,pad=8)
ax.grid(axis='y',color=grid,linewidth=.8)
ax.set_xlim(0,4)
ax.set_ylim(2.8,6.7)
ax.set_xticks([0,1,1.6,2.5,3,4])
ax.set_yticks([3,4,5,6])
def pct(x,p):return f'{x:g}%'
for axis in [ax.xaxis,ax.yaxis]:axis.set_major_formatter(FuncFormatter(pct))
ax.axhline(5,color=red,linestyle=(0,(4,3)),lw=1.3)
ax.text(0.04,5.12,'5% target',color=red,fontsize=10)
ax.axvline(1.6,color=gray,linestyle=(0,(2,3)),lw=1)
for key,label,color in [('mean','Global score',blue),('rank_per_stream','Within stream',teal),('oracle','Oracle',gray)]:
    rows=[x for x in data('frontier') if x['policy']==key]
    ax.plot([float(x['coverage_pct']) for x in rows],[float(x['oracle_risk_pct']) for x in rows],
            lw=2.6 if key!='oracle' else 1.8,color=color,label=label,ls='--' if key=='oracle' else '-')
    p=next(float(x['oracle_risk_pct']) for x in rows if int(x['calls'])==32768)
    ax.scatter([1.6],[p],color=color,edgecolors='white',s=65,zorder=10)
ax.legend(ncol=3,loc='lower left',bbox_to_anchor=(-.025,1.015),frameon=False,
          fontsize=10.8,handlelength=1.8,columnspacing=1.6,borderpad=0,labelcolor=navy)
ax.set_xlabel('Fraction of sites answered',labelpad=10)
ax.annotate('4.72% at 16 calls per stream',xy=(1.6,4.719),xytext=(1.9,3.28),
            arrowprops=dict(arrowstyle='-',color=teal,shrinkB=6,connectionstyle='angle,angleA=0,angleB=80'),
            color=teal,fontweight='bold',fontsize=10)
bx=fig.add_axes([.737,.205,.202,.46])
vals={r['arm']:int(r['wrong']) for r in data('skew_switches')}
vals.update({r['arm']:int(r['wrong']) for r in data('projection')})
arms=['gls','online_mle','replay','node_only','collapse','collapse_node','project_crown_draws']
names=['Correlation weights','Online MLE','JC69 replay','Root at a node','Collapse edges','Collapse + node','True labels*']
colors=[gray,gray,blue,gray,teal,teal,'#A9B8C5']
yy=np.arange(len(arms))[::-1]
bx.barh(yy,[vals[a] for a in arms],height=.56,color=colors)
bx.set_yticks(yy,names,fontsize=11)
bx.set_xlim(0,308)
bx.set_xticks([0,100,200,300])
bx.set_ylim(-.6,6.6)
bx.grid(axis='x',color=grid,lw=.8)
bx.tick_params(length=0,pad=8)
bx.set_xlabel('Incorrect calls',labelpad=10)
for a,y,c in zip(arms,yy,colors):
    bx.text(vals[a]+6,y,str(vals[a]),ha='left',va='center',color=navy,weight='bold',fontsize=11)
fig.add_artist(plt.Line2D([.056,.956],[.085,.085],color=grid,lw=1))
fig.text(.056,.037,'The 16-call rule made 1,548 errors in 32,768 held-out calls.',fontsize=10.2,color=gray)
fig.text(.577,.037,'* Moving roots using hidden founder labels is a diagnostic only.',color=gray,fontsize=10.2)
fig.savefig(root/'ancestry_findings.png',dpi=170)
