"""Visual checks of the transit shape and the seasonal Fourier maps."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from geometry import ROOT,EXPOSURE,windows,baseline,light


def create(kepler,tess,out):
    matplotlib.rcParams.update({"svg.fonttype":"none","svg.hashsalt":"KOI3728",
        "font.size":10,"axes.spines.top":False,"axes.spines.right":False,
        "axes.edgecolor":"#c5d3de","axes.labelcolor":"#213249","text.color":"#213249",
        "xtick.color":"#39536e","ytick.color":"#39536e"})
    geo=pd.read_csv(out/"geometry.csv",index_col=0)
    f=pd.read_csv(out/"lines.csv").freq.to_numpy()[:44]
    pix=pd.read_csv(out/"pixels.csv")
    fig,(a,b)=plt.subplots(1,2,figsize=(11.2,3.95),gridspec_kw={"width_ratios":[1.45,1]})
    fig.subplots_adjust(left=.085,right=.98,top=.8,bottom=.2,wspace=.32)
    fig.text(.025,.914,"Kepler-1517",fontsize=16,fontweight="bold")
    fig.text(.213,.919,"Transit geometry and the source of the oscillations",fontsize=13)
    for label,cache,ld,exposure,col in [
            ("TESS",tess,(.25,.28),120/86400,"#d57f33"),
            ("reference",kepler,(.3221,.2457),EXPOSURE,"#007c80")]:
        q,t,p,_,_=windows(cache,f,tess=label=="TESS")
        g=geo.loc[label]
        pars=[g.a_over_R,g.b,g.k,g.epoch_min/1440]
        fitted=light(t,pars,ld,exposure=exposure)
        y=baseline(q,t,2)(p-fitted)+fitted
        centres=np.arange(-2.4,2.41,.2 if label=="TESS" else .1)
        width=.1 if label=="TESS" else .05
        yy=[y[abs(t*24-x)<width].mean() for x in centres]
        a.scatter(centres,yy,s=15,c=col,alpha=.85)
        grid=np.linspace(-2.65,2.65,161)
        a.plot(grid,light(grid/24,pars,ld,exposure=exposure),c=col,
               lw=1.7,label="Kepler" if label=="reference" else "TESS")
    a.set(xlabel="Hours from predicted conjunction",ylabel="Relative flux (ppm)",xlim=(-2.6,2.6))
    a.set_title("A    Integrating each exposure",loc="left",fontsize=11,weight="bold")
    a.legend(loc="lower right",frameon=False)
    for j,(channel,block) in enumerate(pix.groupby("channel")):
        h=block.set_index("id").loc[[4,16,35,3,1,0]]
        b.scatter(h.offset_px,np.arange(6)+(j-1.5)*.115,s=30,
                  color=["#6056a8","#d57f33","#007c80","#4776b9"][j],label=str(channel))
    b.set(yticks=np.arange(6),yticklabels=["1.52845","0.60512","0.96395","0.35882","2F","F"],
          xlabel="Offset from transit centroid (pixels)",xlim=(-.005,.20),ylim=(-.6,5.6))
    b.set_title("B    Four Kepler detector channels",loc="left",fontsize=11,weight="bold")
    b.legend(loc="lower right",frameon=False,ncol=2,columnspacing=.45,handletextpad=.1)
    b.grid(axis="x",alpha=.18)
    fig.savefig(out/"companion.svg",metadata={"Date":None})


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("kepler",type=Path)
    ap.add_argument("tess",type=Path)
    ap.add_argument("--output",type=Path,default=ROOT)
    args=ap.parse_args()
    create(args.kepler,args.tess,args.output)
