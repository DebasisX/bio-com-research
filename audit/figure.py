"""Render the root-trigger comparison directly from the stream counts."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent/'results'
NAVY, TEAL, ORANGE = '#162F48', '#00766F', '#B44621'


def main():
    with (OUT/'root_choices.csv').open() as src:
        rows = {r['fan']:r for r in csv.DictReader(src) if r['p']=='0.01'}
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10.5,
                         'text.color':NAVY, 'axes.labelcolor':NAVY, 'ytick.color':NAVY,
                         'xtick.color':NAVY})
    fig, axes = plt.subplots(1,2,figsize=(10.4,4.1))
    fig.subplots_adjust(left=.09,right=.98,top=.70,bottom=.16,wspace=.32)
    for ax,keys,title in zip(axes,[['2222','2333','3222','3333'],['2332','2323','3223','3232']],
                             ['Vary descendant branching', 'Hold the leaf count at 36']):
        for i,k in enumerate(keys):
            r = rows[k]
            x,y = [100*int(r[tag+'_triggered'])/int(r['streams']) for tag in ('anywhere','local')]
            ax.plot([x,y],[i-.095,i+.095],lw=1.8,color='#AAB9C5')
            ax.scatter([x],[i-.095],s=70,c=ORANGE,marker='s',edgecolor='white',lw=.8,zorder=3)
            ax.scatter([y],[i+.095],s=85,c=TEAL,edgecolor='white',lw=.8,zorder=3)
        ax.axhline(1.5,color='#BBC9D3',lw=1)
        ax.set_title(title,loc='left',fontsize=12,color=NAVY,pad=8,fontweight='bold')
        ax.set_yticks(range(4),keys,fontweight='bold')
        ax.set_xticks(range(0,101,25),[str(x)+'%' for x in range(0,101,25)])
        ax.set(xlim=(-4,104),ylim=(3.5,-.5))
        ax.set_axisbelow(True)
        ax.grid(axis='x',color='#DCE4EA',lw=.8)
        ax.tick_params(length=0,pad=6)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.text(.025,.920,'Share of streams choosing the node rule',fontsize=15,fontweight='bold')
    fig.legend(handles=[Line2D([],[],marker=m,linestyle='None',color=c,label=l,markersize=8)
               for m,c,l in [('s',ORANGE,'Degree anywhere'),('o',TEAL,'Near the clock root')]],
               loc='upper right',bbox_to_anchor=(.99,1.00),ncol=2,frameon=False,
               columnspacing=1.2,handletextpad=.35)
    fig.text(.025,.840,'Each row has 256 streams at p = 0.01. The first digit gives the root degree, followed by three descendant levels.')
    fig.text(.025,.025,'Top two rows in each panel have binary roots. Bottom two have ternary roots.',fontsize=10,color='#455E73')
    fig.savefig(OUT/'root_choices.png',dpi=195,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
