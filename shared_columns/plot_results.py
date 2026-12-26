"""Draw the pilot diagnostics from the exported CSV tables."""
import csv
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
from pathlib import Path


def read(name):
    with (Path('results')/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))


def main():
    blue,navy,dark,gray,orange,teal = '#4464a4','#19344c','#132337','#526b7f','#c26424','#00766c'
    fig=plt.figure(figsize=(11,7.4),dpi=155,facecolor='white')
    fig.text(.072,.923,'When should the estimator commit?',color=dark,size=23,weight='bold')
    fig.text(.072,.875,'128 paired trials   /   1,000 sites per trial   /   8 groups   /   32 shared-column draws',size=12,color=gray)
    fig.text(.072,.78,'Deep drift',size=16,weight='bold',color=navy)
    fig.text(.072,.734,'Points above the diagonal indicate underconfidence.',size=10.5,color=gray)
    fig.text(.565,.78,'95% from one founder',size=16,weight='bold',color=navy)
    fig.text(.565,.734,'Sites accepted at a 99% decision threshold.',size=10.5,color=gray)
    ax=fig.add_axes([.099,.31,.354,.35])
    bx=fig.add_axes([.588,.31,.354,.35])
    ax.plot([25,100],[25,100],lw=1.7,color='#889aa5',ls='--',zorder=2)
    for key,cap,color,mark in [('both16','Earlier combined model',blue,'s'),('shared_soft','Shared soft likelihoods',teal,'o')]:
        rows=[r for r in read('bins') if r['case']=='deep' and r['method']==key and int(r['sites'])>=100]
        ax.plot([float(r['confidence_pct']) for r in rows],[float(r['accuracy_pct']) for r in rows],
                marker=mark,color=color,lw=2.1,ms=5,label=cap)
    ax.set_xlim(25,100)
    ax.set_ylim(25,100)
    ax.set_xticks([25,40,55,70,85,100])
    ax.set_yticks([25,40,55,70,85,100])
    ax.set_xlabel('Predicted confidence')
    ax.set_ylabel('Observed accuracy')
    for key,cap,color,mark in [('mean','Ensemble mean',blue,'s'),('min32','Minimum across draws',teal,'o'),('min32_mass','Minimum with mass penalty',orange,'D')]:
        rows=[r for r in read('checkpoints') if r['case']=='skew95' and r['score']==key and r['threshold']=='0.99']
        xs = [int(r['arrival']) for r in rows]
        ys = [float(r['coverage_pct']) for r in rows]
        bx.step(xs,ys,where='post',color=color,lw=2,label=cap)
        bx.plot(xs,ys,marker=mark,color=color,lw=0,ms=4)
    bx.annotate('49.53% at sample 100',xy=(100,49.53),xytext=(23,46),color=orange,size=11,
                arrowprops={'arrowstyle':'->','color':orange})
    bx.set_xticks([8,24,40,56,72,88,100])
    bx.set_xlim(6,102)
    bx.set_ylim(-3,104)
    bx.set_xlabel('Samples received')
    bx.set_ylabel('Coverage')
    ax.xaxis.set_major_formatter(PercentFormatter(100,0))
    for a in [ax,bx]:
        a.legend(frameon=False,loc='upper left',bbox_to_anchor=(-.03,-.24),fontsize=10.5,labelcolor=navy)
        a.set_axisbelow(True)
        a.grid(axis='y',color='#e1e9ee')
        a.spines[:].set_visible(False)
        a.tick_params(colors=gray,labelsize=10,pad=4,length=0)
        a.yaxis.set_major_formatter(PercentFormatter(100,0))
        for lb in [a.xaxis.label,a.yaxis.label]:
            lb.set_color(navy)
            lb.set_fontsize(11)
        a.xaxis.labelpad=7
        a.yaxis.labelpad=7
    fig.text(.072,.036,'Calibration plot omits bins with fewer than 100 sites. Scores use all sites. The step plot updates only at checkpoints.',
             color=gray,fontsize=9.7)
    fig.savefig('results/decision_coverage.png')
    plt.close(fig)


if __name__=='__main__':
    main()
