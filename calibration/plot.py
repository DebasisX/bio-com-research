"""Plot the risk–coverage and checkpoint results from the summary tables."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import PercentFormatter
import csv


def read(src):
    with (Path('results')/src).open() as f:
        return list(csv.DictReader(f))


def chart():
    fig = plt.figure(figsize=(11,8.8),dpi=160,facecolor='white')
    curves = read('curves.csv')
    history = read('history99.csv')
    navy,gray,teal,purple,orange = '#132a3b','#526475','#067b77','#6553b0','#ae4718'
    fig.text(.078,.927,'Ancestral reconstruction under uncertainty',fontsize=22,color=navy,weight='bold')
    fig.text(.078,.885,'128 paired trials  •  1,000 sites per trial  •  8 stored groups  •  16 distance draws',fontsize=12,color=gray)
    left = fig.add_axes([.088,.54,.55,.225])
    fig.text(.078,.807,'Deep drift',fontsize=16,color=navy,weight='bold')
    fig.text(.217,.808,'How many errors remain as the method answers more sites?',color=gray,fontsize=11)
    for key,name,col,style in [('midpoint','Midpoint',orange,'-'),('root','Root averaging',purple,'-'),
                               ('bootstrap','Distance ensemble','#426e9a',':'),('both','Combined',teal,'-'),
                               ('oracle','True-tree oracle',navy,'--')]:
        data=[r for r in curves if r['case']=='deep' and r['method']==key and float(r['coverage_pct'])>=1]
        left.plot([float(x['coverage_pct']) for x in data],[float(x['risk_pct']) for x in data],
                  color=col,label=name,lw=2.5,linestyle=style)
    left.legend(loc='center left',bbox_to_anchor=(1.055,.51),frameon=False,labelcolor=navy,fontsize=11)
    left.set(xlim=(0,100),ylim=(0,51),xlabel='Sites answered',ylabel='Error among answers')
    left.xaxis.set_major_formatter(PercentFormatter(100,0))
    left.yaxis.set_major_formatter(PercentFormatter(100,0))
    fig.text(.078,.402,'95% from one founder',fontsize=16,color=navy,weight='bold')
    fig.text(.409,.403,'Reversible decisions at the 99% threshold',fontsize=11,color=gray)
    bottom = [fig.add_axes([x,.145,.375,.20]) for x in (.089,.569)]
    for key,policy,label,col in [('midpoint','revise','Midpoint',orange),('both','revise_both','Combined with gate and discount',teal)]:
        data=[r for r in history if r['case']=='skew95' and r['method']==key and r['policy']==policy]
        for ax,field in zip(bottom,('coverage_pct','wrong')):
            ax.plot([int(r['arrival']) for r in data],[float(r[field]) for r in data],'.-',
                    lw=2.4,ms=7,color=col,label=label)
    bottom[0].set_ylabel('Sites answered')
    bottom[0].set_ylim(-3,105)
    bottom[0].yaxis.set_major_formatter(PercentFormatter(100,0))
    bottom[1].set_ylabel('Wrong decisions')
    bottom[1].set_ylim(-12,900)
    for ax in bottom:
        ax.set_xticks([8,24,40,56,72,88,100])
        ax.set_xlabel('Samples received')
    for ax in [left,*bottom]:
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#dfe5eb')
        ax.tick_params(labelsize=10,length=0,pad=5,colors=gray)
        ax.xaxis.label.set_color(navy)
        ax.yaxis.label.set_color(navy)
        ax.xaxis.labelpad=7
        ax.yaxis.labelpad=8
    fig.legend(*bottom[0].get_legend_handles_labels(),loc='lower center',ncol=2,
               bbox_to_anchor=(.50,.019),frameon=False,fontsize=11,labelcolor=navy)
    fig.savefig('results/comparison.png')
    plt.close(fig)


if __name__=='__main__':
    chart()
