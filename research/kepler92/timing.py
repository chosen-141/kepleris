"""Measured timing masks, competing ephemerides and local extrapolation errors."""
import json
import numpy as np
import pandas as pd
import requests

from data import ROOT, KNOWN, TRIAL, ensure, read, cli, centered, mask
from fixed import Window, fixed


def get_timing(cache):
    h16 = {}
    stats = []
    beat = 1/abs(2/KNOWN['c'][0]-1/KNOWN['b'][0])
    for i,(key,(period,epoch,_,_)) in enumerate(KNOWN.items(),1):
        file = cache/f'viz{key}'
        if not file.exists():
            r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',timeout=45,
                             params={'-source':'J/ApJS/225/9/table3','KOI':f'285.0{i}','-out.max':500})
            r.raise_for_status()
            if 'O-C' not in r.text:
                raise ValueError('Timing table unavailable')
            file.write_bytes(r.content)
        a = pd.read_csv(file,sep='\t',comment='#',dtype=str).iloc[2:].copy()
        for k in ('KOI','tn','O-C','e_O-C','Out','Over'):
            a[k] = pd.to_numeric(a[k])
        assert np.allclose(a.KOI,285+i*.01)
        use = a[(a.Out==0)&(a.Over==0)&(a['f_O-C']!='*')&(a['e_O-C']>0)]
        calculated = use.tn.to_numpy()+67.
        observed = calculated+use['O-C'].to_numpy()/1440
        h16[key] = observed
        omc = centered(observed,period,epoch)*1440
        err = use['e_O-C'].to_numpy()
        angle = 2*np.pi*calculated/beat
        X = np.column_stack([np.ones(len(omc)),(calculated-800.)/800,np.sin(angle),np.cos(angle)])
        beta = np.linalg.lstsq(X/err[:,None],omc/err,rcond=None)[0]
        # Scale covariance up for excess scatter. Formal uncertainties only.
        scale = max(1,np.sum(((omc-X@beta)/err)**2)/(len(omc)-4))
        cov = scale*np.linalg.inv((X/err[:,None]).T@(X/err[:,None]))
        amp = np.linalg.norm(beta[2:])
        sem = np.sqrt(beta[2:]@cov[2:,2:]@beta[2:])/amp
        stats.append(dict(planet=key,catalog=len(a),used=len(use),median_abs_min=np.median(abs(omc)),
                          max_abs_min=max(abs(omc)),bc_beat_days=beat,
                          sine_min=beta[2],cosine_min=beta[3],amp_min=amp,formal_se=sem))
    pd.DataFrame(stats).to_csv(ROOT/'known_timing.csv',index=False,float_format='%.9g')
    return h16


def veto(t,h16,width):
    keep = mask(t,scale=width)
    for key,stamps in h16.items():
        for center in stamps:
            if t[0]-1<center<t[-1]+1:
                keep &= abs(t-center)>width*KNOWN[key][2]/24
    return keep


def corrected(series,h16,width=1.05):
    res = []
    for q,t,y,step in series:
        choose = veto(t,h16,width)
        res.append((q,t[choose],y[choose],step))
    return res


def stress(series,h16):
    p,t0,hours,_ = TRIAL
    out = []
    # Use local baselines only; the same selected photons under all variants.
    for width in [1.05,1.5,2.,3.]:
        curves = corrected(series,h16,width)
        groups = [Window(*row) for row in curves]
        for ratio,phase in [(1.,0),(1.,.5),(2.,0),(2.,1),(.5,0),(1.,1/3),(1.,2/3),(1/3,0),(3.,0),(3.,1),(3.,2)]:
            tmp = fixed(groups,(ratio*p,t0+phase*p,hours,0))
            v = tmp.depth.dropna()
            out.append(dict(width=width,period_ratio=ratio,epoch_plus_cycles=phase,
                            events=len(v),depth=v.mean(),sem=v.sem(),positive=(v>0).sum(),
                            median=v.median(),sap=tmp.sap.mean()))
    pd.DataFrame(out).to_csv(ROOT/'aliases.csv',index=False,float_format='%.8g')


def local_fit(series):
    """Quarter resampling conditional on selected ephemeris and usable event set."""
    curves = [Window(*r) for r in series]
    valid = fixed(curves,TRIAL).dropna()
    period,epoch,hours,_ = TRIAL
    wd = hours/24
    # Linear shoulders and fixed observations for the entire trial grid.
    grid_period = period + np.linspace(-.0045,.0045,91)
    grid_shift = np.linspace(-.12,.12,81)
    pivot = 32
    p, delta = np.meshgrid(grid_period,grid_shift,indexing='ij')
    blocks = []
    kept = []
    for q,t,y,step in series:
        dot = np.zeros_like(p)
        norm = np.zeros_like(p)
        for row in valid[valid.chunk==q].itertuples():
            u = t-row.bkjd
            shoulders = (abs(u)>.40)&(abs(u)<.65)
            if min((shoulders&(u>0)).sum(),(shoulders&(u<0)).sum())<4:
                continue
            m = abs(u)<.40
            line = np.polyfit(u[shoulders],y[shoulders,0],1)
            v = np.polyval(line,u[m])-y[m,0]
            mid = delta + (row.cycle-pivot)*(p-period)
            w = np.clip(.5+(wd/2-abs(u[m][None,None,:]-mid[:,:,None]))/step,0,1)
            dot += w@v
            norm += np.sum(w*w,axis=2)
            kept.append(row.cycle)
        if norm.sum()>0:
            blocks.append([dot.ravel(),norm.ravel()])
    rng = np.random.default_rng(9192)
    arr = np.array(blocks)
    score = arr[:,0].sum(0)/np.sqrt(arr[:,1].sum(0))
    top = np.argmax(score)
    trials = rng.multinomial(len(arr),np.full(len(arr),1/len(arr)),size=4000)
    indices = []
    for matrix in np.array_split(trials,40):
        z = (matrix@arr[:,0])/np.sqrt(np.maximum(matrix@arr[:,1],1e-8))
        indices.extend(z.argmax(axis=1))
    indices = np.array(indices)
    pb = p.ravel()[indices]
    db = delta.ravel()[indices]
    pb0,db0 = p.ravel()[top],delta.ravel()[top]
    def pct(x):
        return np.quantile(x,[.025,.5,.975]).tolist()
    predicted = {}
    for cycle in [0,32,64,207,261,300,350]:
        off = db+(cycle-pivot)*(pb-period)
        predicted[cycle] = dict(reference_bkjd=epoch+cycle*period,
                                offset_hour=pct(24*off),
                                within_half_duration=float((abs(off)<wd/2).mean()))
    result = dict(events=len(kept),quarters=len(blocks),best_period=pb0,
                  best_epoch=epoch+db0-pivot*(pb0-period),period95=pct(pb),
                  edge_count=int(((pb==p.min())|(pb==p.max())|(abs(db)>=.12)).sum()),
                  draws=len(pb),predicted=predicted)
    (ROOT/'timing.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
    return pb,db


if __name__=='__main__':
    args = cli()
    series = read(ensure(args.cache,args.full))
    h16 = get_timing(args.cache)
    stress(series['LC'],h16)
    local_fit(corrected(series['LC'],h16))
