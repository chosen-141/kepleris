"""Compare the two strongest Kepler local-grid folds across products."""
import json
import numpy as np
import pandas as pd
from data import ROOT, TRIAL, cli, ensure, read, centered
from fixed import windows, fixed
from velocities import load_rvs, fit, BANDS


def run(series,rv):
    p,e,h,_ = TRIAL
    t,y,err,s = rv
    control = json.loads((ROOT/'placebos.json').read_text())['deeper_period_offset_score']
    rows = []
    for a,off,_ in [(p,0,0),(p/3,0,0),*control]:
        row = dict(period=a,epoch=e+off)
        for group in ['LC','SC','SPOC']:
            data = fixed(windows(series[group],'trial'),(a,e+off,h,0.)).dropna()
            row[group+'_n'] = len(data)
            row[group+'_depth'] = data.depth.mean()
            row[group+'_sem'] = data.depth.sem()
            if group=='LC':
                m = abs(centered(data.bkjd,p,e))>3*h/24
                row['unshared_n'] = int(m.sum())
                row['unshared_depth'] = data.depth[m].mean()
                row['unshared_sem'] = data.depth[m].sem()
        for activity in [False,True]:
            cols = [np.ones(len(t))]
            if activity:
                cols.append((s-s.mean())/.01)
            for key,(period,epoch,_,_) in BANDS.items():
                if key=='trial':
                    period,epoch = a,e+off
                cols.append(-np.sin(2*np.pi*(t-epoch)/period))
            beta,se,_,_ = fit(np.column_stack(cols),y,np.hypot(err,3.2469))
            k = 'SHK' if activity else 'raw'
            row[k+'_K'] = beta[-1]
            row[k+'_sem'] = se[-1]
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT/'alternate.csv',index=False,float_format='%.11g')
    print(df.round(3).to_string(index=False))


if __name__=='__main__':
    cfg = cli()
    run(read(ensure(cfg.cache,cfg.full)),load_rvs(cfg.cache))
