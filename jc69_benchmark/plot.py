"""Draw a two-panel summary from the benchmark tables."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

out=Path('results')
def read(table):
    with (out/(table+'.csv')).open() as f:
        return list(csv.DictReader(f))
bins=read('bins')
sk=read('skew_changes')[1:]
scores={row['method']:row for row in read('point_scores') if row['case']=='deep'}
ink='#142C41'
grey='#53697A'
gold='#CA5C24'
jade='#00776F'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':'#C0CED5',
                     'xtick.color':grey,'ytick.color':grey,'axes.spines.top':False,
                     'axes.spines.right':False,'font.family':'DejaVu Sans'})
fig=plt.figure(figsize=(13,6.7),facecolor='white')
fig.text(.06,.927,'What changed with the JC69 likelihood distance?',fontsize=21,weight='bold')
fig.text(.06,.865,'128 paired streams per setting    /    1,000 sites per stream    /    8 centroids    /    32 shared-column draws',color=grey,fontsize=12)
fig.add_artist(Line2D([.06,.95],[.823,.823],transform=fig.transFigure,color='#CDDBE1',lw=1.))
ax=fig.add_axes([.088,.209,.365,.489])
ax2=fig.add_axes([.62,.209,.322,.489])
for a in (ax,ax2):
    a.grid(True,axis='y',color='#E5ECEE',lw=.85)
    a.set_axisbelow(True)
    a.tick_params(length=0,pad=6)
fig.text(.06,.758,'Deep drift',weight='bold',fontsize=15)
fig.text(.55,.758,'95% dominant lineage',weight='bold',fontsize=15)
ax.plot([24,100],[24,100],color='#8193A3',lw=1.35,ls='--',zorder=2)
for name,lab,col,marker in [('expected','Expected mismatch',gold,'s'),('mle','JC69 MLE',jade,'o')]:
    r=[v for v in bins if v['case']=='deep' and v['method']==name and int(v['sites'])>=100]
    ax.plot([float(v['confidence_pct']) for v in r],[float(v['accuracy_pct']) for v in r],
        marker=marker,color=col,label=lab,lw=2.2,markersize=5.3)
ax.set(xlabel='Mean predicted confidence (%)',ylabel='Observed accuracy (%)',
       xlim=(25,100),ylim=(25,100),xticks=[30,45,60,75,90],yticks=[30,45,60,75,90])
ax.legend(loc='lower right',frameon=False,fontsize=10)
ax.text(.04,.929,'ECE fell from %.2f to %.2f pp' % (float(scores['expected']['ece_pp']),float(scores['mle']['ece_pp'])),transform=ax.transAxes,weight='bold')
ax2.set_ylim(0,163)
for k,(method,col) in enumerate([('expected',gold),('mle',jade)]):
    vals=[int(row[method+'_wrong']) for row in sk]
    rects=ax2.bar([-.18+.36*k,.82+.36*k],vals,width=.305,color=col)
    ax2.bar_label(rects,labels=[str(v) for v in vals],color=ink,fontsize=13,weight='bold',padding=4)
ax2.set_ylabel('Incorrect calls')
ax2.set_yticks([0,30,60,90,120,150])
ax2.set_xticks([0,1],['Founder differs\nfrom root','Founder matches\nroot'])
ax2.set_xlim(-.56,1.56)
ax2.text(.56,.845,'All 73 extra errors\ncame from 8 streams.',transform=ax2.transAxes,weight='bold',fontsize=10.5)
fig.text(.06,.061,'Dashed line shows perfect calibration. Points show confidence bins with at least 100 sites. ECE uses all bins.',fontsize=10.6,color=grey)
fig.savefig(out/'jc69_results.png',dpi=165)
