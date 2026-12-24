"""Kepler signal-shape, slow variation and auxiliary flux control diagnostics."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import LombScargle
from data import ROOT, TRIAL, BANDS, cli, ensure, read, mask, centered
from fixed import fixed, Window


def auxiliary(paths):
    rows = []
    for group,f in paths:
        if group!='LC':
            continue
        with fits.open(f) as h:
            d = h[1].data
            t = d['TIME'].astype(float)
            m = (d['SAP_QUALITY']==0)&np.isfinite(t+d['PDCSAP_FLUX']+d['SAP_FLUX'])&mask(t)
            for k in ['SAP_BKG','POS_CORR1','POS_CORR2','MOM_CENTR1','MOM_CENTR2']:
                v = d[k].astype(float)
                good = m&np.isfinite(v)
                if good.sum()<100:
                    continue
                y = (v[good]-np.median(v[good]))*(1 if k=='SAP_BKG' else 1e6)
                win = Window(h[0].header['QUARTER'],t[good],np.column_stack([y,y]),np.nanmedian(np.diff(t)))
                events = fixed([win],TRIAL)
                for event in events.dropna().itertuples():
                    rows.append((k,event.chunk%4,event.depth))
    df = pd.DataFrame(rows,columns=['variable','quarter_mod4','out_minus_in'])
    all_seasons = df.assign(quarter_mod4='all')
    out = pd.concat([df,all_seasons]).groupby(['variable','quarter_mod4']).out_minus_in
    out.agg(['size','mean','sem','median']).to_csv(ROOT/'auxiliary.csv',float_format='%.8g')


def variability(series):
    p,epoch,h,_ = TRIAL
    # Exclude trial and known windows before testing the stellar continuum.
    sets = []
    for q,t,y,dt in series:
        keep = mask(t)&(abs(centered(t,p,epoch))>h/24)
        time = t[keep]
        x = y[keep,0]
        sets.append(np.column_stack([time,x-np.polyval(np.polyfit(time,x,1),time)]))
    all_data = np.vstack(sets)
    rows = []
    for name,a in [('full',all_data),('first',np.vstack(sets[:9])),('last',np.vstack(sets[9:]))]:
        ls = LombScargle(a[:,0],a[:,1])
        f,v = ls.autopower(minimum_frequency=1/50,maximum_frequency=1/2,samples_per_peak=8)
        for k in [1,2,3,4]:
            test = ls.power(k/p)
            amp = np.linalg.norm(ls.model_parameters(k/p)[1:])
            rows.append(dict(group=name,samples=len(a),strongest_d=1/f[v.argmax()],
                             peak=v.max(),harmonic=k,period=p/k,power=test,
                             larger_fraction=(v>test).mean(),amplitude_ppm=amp))
    pd.DataFrame(rows).to_csv(ROOT/'variability.csv',float_format='%.8g',index=False)


def profiles(series):
    rows = []
    for label in ['LC','SC','SPOC']:
        for key in ['trial','b']:
            params = BANDS[key]
            duration = params[2]/24
            edges = np.linspace(-1.75,1.75,15)
            traces = []
            for chunk,t,y,step in series[label]:
                m = mask(t,key)
                t,v = t[m],y[m,0]
                ev = fixed([Window(chunk,t,y[m],step)],params)
                for row in ev.dropna().itertuples():
                    u = (t-row.bkjd)/duration
                    shoulder = (abs(u)>=.8)&(abs(u)<1.8)
                    base = np.polyfit(u[shoulder],v[shoulder],1)
                    bins = np.searchsorted(u,edges)
                    traces.append([np.mean(v[l:r]-np.polyval(base,u[l:r])) if l<r else np.nan
                                   for l,r in zip(bins[:-1],bins[1:])])
            a = pd.DataFrame(traces)
            for i,x in enumerate((edges[1:]+edges[:-1])/2):
                rows.append(dict(group=label,signal=key,x=x,events=a[i].count(),flux=a[i].mean(),
                                 sem=a[i].sem()))
    table = pd.DataFrame(rows)
    table.to_csv(ROOT/'profiles.csv',float_format='%.8g',index=False)
    return table


def draw(table):
    import matplotlib.pyplot as plt
    plt.rcParams.update({'svg.hashsalt':'6196457','svg.fonttype':'none','font.size':9,
                         'axes.spines.right':False,'axes.spines.top':False})
    fig,axs = plt.subplots(2,3,figsize=(10,5.6),layout='constrained')
    for i,(key,desc) in enumerate([('trial','21.405 d test'),('b','Kepler-92 b')]):
        for j,(group,name) in enumerate([('LC','Kepler  ·  long'),('SC','Kepler  ·  short'),('SPOC','TESS  ·  2 min')]):
            a = table[(table.group==group)&(table.signal==key)]
            ax = axs[i,j]
            ax.axvspan(-.5,.5,color='#f7ebcf')
            ax.axhline(0,lw=.8,color='#95a2a8')
            ax.errorbar(a.x,a.flux,yerr=a['sem'],fmt='o-',ms=4,lw=1.2,capsize=2,
                        color=['#076c73','#af4326'][i])
            ax.set_title(name+'   /   '+desc,fontsize=10,loc='left',pad=10)
            ax.set_xticks([-1.5,-1,-.5,0,.5,1,1.5])
            if j==0:
                ax.set_ylabel('Relative flux (ppm)')
            if i==1:
                ax.set_xlabel('Time from center (durations)')
    fig.savefig(ROOT/'profiles.svg',metadata={'Date':None})
    plt.close(fig)


if __name__=='__main__':
    cfg = cli()
    paths = ensure(cfg.cache,cfg.full)
    auxiliary(paths)
    series = read(paths)
    variability(series['LC'])
    draw(profiles(series))
