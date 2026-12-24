"""Independent, fixed-window photometry. See PROTOCOL.md for the primary test."""
import numpy as np
import pandas as pd
from data import ROOT, BANDS, TRIAL, cli, ensure, read, mask


class Window:
    """Fast local linear fits by cumulative sums on one continuous archive product."""
    def __init__(self,chunk,t,y,step):
        self.chunk, self.t, self.step = int(chunk),t,step
        u = t-t[0]
        self.stats = np.vstack([np.zeros(7),np.cumsum(np.column_stack([
            np.ones(len(t)), u, u*u, y, y*u[:,None]]),axis=0)])

    def estimate(self,centers,wd):
        times = np.atleast_1d(centers)
        edges = self.t.searchsorted(times[:,None]+wd*np.array([-1.8,-.8,-.5,.5,.8,1.8]))
        left, inside, right = [self.stats[edges[:,j+1]]-self.stats[edges[:,j]] for j in (0,2,4)]
        ok = (inside[:,0]>=.45*wd/self.step)&(np.minimum(left[:,0],right[:,0])>=.25*wd/self.step)
        a = left+right
        with np.errstate(divide='ignore',invalid='ignore'):
            tbar = a[:,1]/a[:,0]
            offset = inside[:,1]/inside[:,0]-tbar
            det = a[:,2]-a[:,1]*tbar
            model = a[:,3:5]/a[:,0,None]
            slope = (a[:,5:7]-a[:,3:5]*tbar[:,None])/det[:,None]
            depths = model+offset[:,None]*slope-inside[:,3:5]/inside[:,0,None]
        depths[~ok] = np.nan
        return depths, np.stack([v[:,0] for v in [left,inside,right]],axis=1)


def windows(series,key):
    groups = []
    for chunk,t,y,step in series:
        m = mask(t,key)
        groups.append(Window(chunk,t[m],y[m],step))
    return groups


def fixed(groups,params):
    period,epoch,hours,_ = params
    rows = []
    for group in groups:
        t = group.t
        n = np.arange(np.ceil((t[0]-epoch)/period),np.floor((t[-1]-epoch)/period)+1)
        centers = epoch+n*period
        depths,counts = group.estimate(centers,hours/24)
        for cycle,c,d,num in zip(n,centers,depths,counts):
            rows.append(dict(chunk=group.chunk,cycle=int(cycle),bkjd=c,left=int(num[0]),
                             core=int(num[1]),right=int(num[2]),depth=d[0],sap=d[1]))
    return pd.DataFrame(rows,columns='chunk cycle bkjd left core right depth sap'.split())


def shifted(groups,params,shifts):
    """Each trial shares one offset across all observed cycles and sectors."""
    period,epoch,hours,_ = params
    total = np.zeros(len(shifts))
    count = np.zeros(len(shifts),int)
    for group in groups:
        t = group.t
        n = np.arange(np.floor((t[0]-epoch)/period),np.ceil((t[-1]-epoch)/period)+1)
        for cycle in n:
            centers = epoch+cycle*period+shifts
            i = np.flatnonzero((centers>=t[0])&(centers<=t[-1]))
            depths = group.estimate(centers[i],hours/24)[0][:,0]
            keep = np.isfinite(depths)
            total[i[keep]] += depths[keep]
            count[i[keep]] += 1
    return total/np.maximum(count,1), count


def assess(series):
    rng = np.random.default_rng(9201)
    stats, rows, injections = [], [], []
    for label,curves in series.items():
        for key,params in BANDS.items():
            groups = windows(curves,key)
            data = fixed(groups,params)
            data['group'], data['signal'] = label,key
            rows.append(data)
            valid = data.depth.dropna()
            record = dict(group=label,signal=key,windows=len(data),usable=len(valid),
                          depth=valid.mean(),sem=valid.sem(),sap=data.sap.mean(),positive=(valid>0).sum())
            if label=='SPOC' and len(valid):
                p,epoch,hours,ref = params
                trials = rng.uniform(-p/2,p/2,40000)
                # Remove random phases overlapping any part of the expected event.
                trials = trials[abs(trials)>2.4*hours/24]
                means,counts = shifted(groups,params,trials)
                samples = means[counts==len(valid)]
                record.update(null_n=len(samples), null_median=np.median(samples),
                              null_sd=np.std(samples,ddof=1), exceed=(samples>=valid.mean()).sum(),
                              phase_p=(1+(samples>=valid.mean()).sum())/(1+len(samples)))
                if key=='trial':
                    # 99th percentile set on one half of random offsets.
                    threshold = np.quantile(samples[::2],.99)
                    test = samples[1::2]
                    for depth in [0,ref,50.,100.,150.,200.,300.,400.]:
                        # For box-shaped signals exactly inside the frozen core, the
                        # per-window depth shifts by precisely the injected amount.
                        injections.append(dict(depth=depth,threshold=threshold,offsets=len(test),
                                               recovered=(test+depth>threshold).sum()))
            stats.append(record)
    result = pd.DataFrame(stats)
    result.to_csv(ROOT/'fixed.csv',index=False,float_format='%.9g')
    pd.concat([r for r in rows if len(r)]).to_csv(ROOT/'events.csv',index=False,float_format='%.12g')
    pd.DataFrame(injections).to_csv(ROOT/'power.csv',index=False,float_format='%.9g')
    print(result.round(3).to_string(index=False))


if __name__=='__main__':
    args = cli()
    assess(read(ensure(args.cache,args.full)))
