"""Sector-level diagnostic. Run from check.py."""
import matplotlib as mpl
from matplotlib.figure import Figure
from scipy.stats import t as student
import numpy as np
import pandas as pd


def plot(out, frame, folds):
    bins = np.arange(-5.,5.001,1/6)
    series = []
    for sec in frame.sector:
        us, vs = zip(*[(u,v) for k,u,v in folds if k==sec])
        t, y = np.hstack(us)*24, np.hstack(vs)
        count = np.histogram(t,bins)[0]
        sums = np.histogram(t,bins,weights=y)[0]
        series.append(np.divide(sums,count,out=np.full_like(sums,np.nan),where=count>0))
    times = (bins[1:]+bins[:-1])/2
    mean = np.nanmean(series,axis=0)
    err = np.nanstd(series,axis=0,ddof=1)/np.sqrt(np.sum(np.isfinite(series),axis=0))
    pd.DataFrame(dict(hours=times,ppm=mean,sem=err)).to_csv(out/'fold.csv',index=False,float_format='%.8g')
    ink, teal, warm = '#192f47','#0b7d85','#b8592c'
    style = {'svg.fonttype':'none','svg.hashsalt':'KIC7515679','font.size':9,
             'axes.edgecolor':ink,'axes.labelcolor':ink,'text.color':ink,
             'xtick.color':ink,'ytick.color':ink,'axes.spines.top':False,'axes.spines.right':False}
    with mpl.rc_context(style):
        fig = Figure(figsize=(9.6,3.6),layout='constrained')
        a,b = fig.subplots(1,2)
        for ax in [a,b]:
            ax.axhline(0,lw=.7,color=ink)
        a.errorbar(times,mean,yerr=err,fmt='.',ms=5,color=teal,ecolor='#75a8af',lw=.9)
        a.set(xlabel='Hours from Kepler prediction',ylabel='Flux residual (ppm)')
        a.set_title('39 TESS events   /   10-minute bins',loc='left',weight='bold')
        b.set_title('Sine term at the orbital frequency',loc='left',weight='bold')
        x = np.arange(len(frame))
        center = frame.sin1.mean()
        half = student.ppf(.975,len(x)-1)*frame.sin1.sem()
        b.axhspan(center-half,center+half,facecolor=teal,alpha=.13)
        b.axhline(center,color=teal,ls='--')
        b.scatter(x,frame.sin1,color=warm,s=28)
        b.set_xticks(x,labels=frame.sector)
        b.set(xlabel='TESS sector',ylabel='Signed coefficient (ppm)')
        fig.suptitle('Kepler-1517   /   An independent photometric test',weight='bold')
        fig.savefig(out/'comparison.svg',metadata={'Date':None})
