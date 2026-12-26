"""Optional rendering helper. The verification scripts do not need Matplotlib."""
from pathlib import Path
from math import exp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter


def draw():
    navy, rust, sea, muted = "#173650", "#B04819", "#007364", "#435F70"
    with plt.rc_context({"font.family":"DejaVu Sans", "font.size":11}):
        fig, axes = plt.subplots(1, 2, figsize=(12.8, 5.6))
        fig.subplots_adjust(left=.082,right=.975,top=.76,bottom=.195,wspace=.21)
        for i,ax in enumerate(axes):
            ax.set_axisbelow(True)
            ax.set(xlim=(0,4.04),ylim=(0,1.035))
            ax.xaxis.set_major_locator(FixedLocator(range(5)))
            ax.yaxis.set_major_locator(FixedLocator([0,.25,.5,.75,1]))
            ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f"{v:g}"))
            ax.grid(axis="y",color="#DCE6EA",lw=.9)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            for side in ["left","bottom"]:
                ax.spines[side].set_color("#93A9B2")
            ax.set_xlabel("Time in relaxation units",color=muted,labelpad=10)
            ax.tick_params(length=0, pad=8,labelcolor=muted)
            x0 = ax.get_position().x0
            fig.text(x0,.914,["01    POINTWISE LIMIT","02    COSPECTRAL WALKS"][i],
                     weight="bold",color=[rust,sea][i],fontsize=10)
            fig.text(x0,.838,["The value at time 1 matters","Same eigenvalues, different distances"][i],
                     fontsize=16,color=navy,weight="bold")
        ax=axes[0]
        ax.set_ylabel("Total variation distance",color=muted,labelpad=10)
        t=[i/200 for i in range(801)]
        a,b=exp(-1),exp(-1)/2
        ax.plot(t[:201],[exp(-x) for x in t[:201]],lw=3,color=navy)
        ax.plot(t[200:],[exp(-x)/2 for x in t[200:]],lw=3,color=navy)
        ax.plot([1,1],[b,a],dashes=[2,2],c=rust,lw=1.2)
        for y,fc in [(a,rust),(b,"white")]:
            ax.plot(1,y,marker="o",ms=8,mfc=fc,mec=rust,mew=1.9,zorder=3)
        opts={"arrowstyle":"-","color":rust,"shrinkB":7,"lw":1.1}
        ax.annotate("Value   0.3679",(1,a),(1.52,.475),color=rust,weight="bold",arrowprops=opts)
        ax.annotate("Right limit   0.1839",(1,b),(1.52,.263),color=rust,weight="bold",arrowprops=opts)
        ax.text(.6,.82,r"$e^{-t}$",color=navy,size=15)
        ax.text(2.6,.115,r"$e^{-t}/2$",color=navy,size=14)
        ax=axes[1]
        ax.plot(t,[exp(-x)*(1+x) for x in t],lw=3,color=sea)
        ax.plot(t,[exp(-x) for x in t],lw=2.8,dashes=[5,2],color=navy)
        ax.fill_between(t,[exp(-x) for x in t],[exp(-x)*(1+x) for x in t],color=sea,alpha=.08)
        ax.text(1.55,.67,r"$(1+t)e^{-t}$",color=sea,fontsize=15)
        ax.text(.53,.29,r"$e^{-t}$",color=navy,fontsize=15)
        fig.text(.082,.034,"Limits in Theorems 2 and 4. The two panels use separate sequences of finite graphs.",
                 fontsize=10,color=muted)
        fig.savefig(Path(__file__).resolve().parents[1]/"profiles.png",dpi=140,
                    facecolor="white",metadata={"Software":"Matplotlib"})
        plt.close(fig)


if __name__=="__main__":
    draw()
