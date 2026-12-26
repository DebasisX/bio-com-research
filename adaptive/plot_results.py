"""Create the report figure using saved aggregate tables only."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent / "results"
def read(filename):
    with (OUT / filename).open() as f:
        return list(csv.DictReader(f))


def main():
    ink, gray, light = "#112F46", "#47627A", "#D8E2EA"
    teal, blue, red = "#00796B", "#2D5F9D", "#BB482B"
    plt.rcParams.update({"font.size":11, "text.color":ink, "axes.labelcolor":gray,
                         "xtick.color":gray, "ytick.color":gray, "axes.axisbelow":True})
    fig=plt.figure(figsize=(15,6.8), facecolor="white")
    fig.text(.043,.928,"Root placement and site selection on new streams", fontsize=22, weight="bold")
    fig.text(.043,.872,"Two separate experiments     /     1,000 scored sites per stream     /     8 retained groups     /     32 shared-column draws", fontsize=12, color=gray)
    for h in (.838,.105):
        fig.add_artist(plt.Line2D([.043,.961],[h,h],color=light,lw=1))
    fig.text(.043,.77,"When should the root be a node?",weight="bold",fontsize=15)
    fig.text(.043,.718,"Change in error from the JC69 replay, 256 streams per row",color=gray)
    fig.text(.545,.77,"Which streams meet the 5% target?",weight="bold",fontsize=15)
    fig.text(.545,.718,"4,096 held-out streams at equal total coverage of 50.9%",color=gray)
    ax=fig.add_axes([.169,.222,.312,.443])
    bx=fig.add_axes([.636,.222,.305,.37])
    for a in (ax,bx):
        for spine in a.spines.values():
            spine.set_visible(False)
        a.grid(axis="x",color=light,lw=.8)
        a.tick_params(length=0, pad=8)
    rec={r["case"]:r for r in read("support_scores.csv") if r["arm"]=="majority_node"}
    order=["skew95","balanced3","balanced4","balanced2","deep","fault_low","fault_high"]
    labels=["95% skew","Ternary","Four-way","Binary","Deep binary","Low noise","Higher noise"]
    ax.set_yticks(np.arange(7),labels)
    ax.set_xlim(-.065,.065)
    ax.set_ylim(6.7,-.6)
    ax.set_xticks([-.06,-.03,0,.03,.06],["−0.06","−0.03","0","+0.03","+0.06"])
    ax.axvline(0,color=gray,lw=1.1)
    for y,key in enumerate(order):
        r=rec[key]
        x,lo,hi=[float(r[s]) for s in ("delta_pp","lo_pp","hi_pp")]
        c=teal if x<0 else red
        ax.plot([lo,hi],[y,y],color=c,linewidth=2.4,solid_capstyle="round")
        ax.scatter([x],[y],s=63,facecolor=c,edgecolor="white",zorder=4)
    ax.set_xlabel("Change in percentage points",labelpad=11)
    fig.text(.043,.047,"Dots show the majority rule. Lines show paired 95% bootstrap intervals.",fontsize=10,color=gray)
    tab={(r["policy"],r["regime"]):float(r["observed_pct"]) for r in read("mixture_scores.csv")
         if float(r["target_pct"])==5.}
    tags=["global","routed","equal_rank"]
    y=np.arange(3)*1.3
    bx.set_yticks(y,["Global score","Separate quotas","Equal quotas"])
    bx.set_ylim(y[-1]+.62,-.65)
    bx.set_xlim(0,28.9)
    bx.set_xticks([0,5,10,15,20,25],[str(i)+"%" for i in (0,5,10,15,20,25)])
    bx.axvline(5,color=red,ls=(0,(4,3)),lw=1.5)
    for name,label,offset,c in [("all","Overall",-.194,blue), ("deep","Deep streams",.194,teal)]:
        values=[tab[t,name] for t in tags]
        bx.barh(y+offset,values,color=c,height=.31,label=label)
        for loc,value in zip(y+offset,values):
            bx.text(value+.45,loc,f"{value:.2f}%",va="center",ha="left",color=ink,fontsize=10,
                    bbox=dict(facecolor="white",edgecolor="none",pad=.25))
    bx.set_xlabel("Error among selected sites",labelpad=11)
    bx.legend(loc="lower left",bbox_to_anchor=(-.015,1.025),ncol=2,frameon=False,borderpad=0)
    fig.text(.545,.047,"The separate quotas selected 1,000 easy sites and 18 deep sites per stream.",fontsize=10,color=gray)
    fig.savefig(OUT/"adaptive.png",dpi=160)


if __name__ == "__main__":
    main()
