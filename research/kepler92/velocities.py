"""Independent circular, cophasal RV check of published Keck velocities."""
import requests
import numpy as np
import pandas as pd
from data import BANDS, ROOT, cli


def load_rvs(cache):
    file = cache/'kg2'
    if not file.exists():
        cache.mkdir(parents=True,exist_ok=True)
        r = requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',timeout=45,
                         params={'-source':'J/ApJS/270/8/table2','Syst':'K00285','-out.max':500})
        r.raise_for_status()
        if 'e_RV' not in r.text:
            raise ValueError('KGPS table unavailable')
        file.write_bytes(r.content)
    a = pd.read_csv(file,comment='#',sep='\t',dtype=str).iloc[2:]
    assert (a.Syst=='K00285').all() and len(a)==23
    t,y,err,s = [a[k].astype(float).to_numpy() for k in ['BJD','RV','e_RV','SHK']]
    return t-4833,y,err,s


def fit(X,y,sigma):
    xw,yw = X/sigma[:,None],y/sigma
    beta = np.linalg.lstsq(xw,yw,rcond=None)[0]
    chi = np.sum((yw-xw@beta)**2)
    red = chi/(len(y)-len(beta))
    cov = max(1,red)*np.linalg.inv(xw.T@xw)
    return beta,np.sqrt(np.diag(cov)),chi,red


def compare(data):
    t,y,err,s = data
    rows = []
    for jitter in [3.2469,0.,6.]:
        sigma = np.hypot(err,jitter)
        for trend,activity in [(False,False),(True,False),(False,True),(True,True)]:
            cols = [np.ones(len(t))]
            if trend:
                cols.append((t-t.mean())/365.25)
            if activity:
                cols.append((s-s.mean())/.01)
            cols.extend([-np.sin(2*np.pi*(t-epoch)/p) for p,epoch,_,_ in BANDS.values()])
            X = np.column_stack(cols)
            beta,se,chi,red = fit(X,y,sigma)
            base = fit(X[:,:-1],y,sigma)[2]
            loo = []
            for j in range(len(t)):
                m = np.arange(len(t))!=j
                loo.append(fit(X[m],y[m],sigma[m])[0][-1])
            row = dict(n=len(t),span=np.ptp(t),
                       jitter=jitter,trend=trend,activity=activity,red_chi2=red,
                       delta_bic=chi-base+np.log(len(t)),loo_min=min(loo),loo_max=max(loo))
            for key,value,e in zip(BANDS,beta[-4:],se[-4:]):
                row[key] = value
                row[key+'_se'] = e
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT/'velocities.csv',index=False,float_format='%.8g')
    print(out.head(4).round(3).to_string(index=False))





def profiled(data):
    """Fit unknown extra Gaussian white noise. Compare aliases and activity proxies."""
    from scipy.optimize import minimize_scalar
    t,y,err,s = data
    rows = []
    p,epoch,_,_ = BANDS['trial']
    for activity in [False,True]:
        cols = [np.ones(len(t))]
        if activity:
            cols.append((s-s.mean())/.01)
        cols.extend([-np.sin(2*np.pi*(t-e)/period)
                     for key,(period,e,_,_) in BANDS.items() if key!='trial'])
        base = np.column_stack(cols)
        def profile(X,keep):
            def loss(jitter):
                sigma = np.hypot(err[keep],jitter)
                chi2 = fit(X[keep],y[keep],sigma)[2]
                return chi2+2*np.log(sigma).sum()
            opt = minimize_scalar(loss,bounds=(0.,20.),method='bounded')
            sigma = np.hypot(err[keep],opt.x)
            beta,se = fit(X[keep],y[keep],sigma)[:2]
            return beta,se,opt.x,opt.fun+(len(beta)+1)*np.log(keep.sum())
        for selection,keep in [('all',np.ones(len(t),dtype=bool)),
                               ('omit_min_SHK',s>s.min()),('late',t>3000)]:
            bic0 = profile(base,keep)[-1]
            for ratio in [1.,1/3,.5,2.]:
                sine = -np.sin(2*np.pi*(t-epoch)/(ratio*p))
                full = np.column_stack([base,sine])
                beta,se,j,bic = profile(full,keep)
                rows.append(dict(selection=selection,n=keep.sum(),activity=activity,
                                 ratio=ratio,jitter=j,K=beta[-1],K_se=se[-1],
                                 delta_bic=bic-bic0,activity_per_001=beta[1] if activity else np.nan))
    out = pd.DataFrame(rows)
    out.to_csv(ROOT/'profiled.csv',index=False,float_format='%.8g')
    print(out.round(3).to_string(index=False))


if __name__=='__main__':
    rv = load_rvs(cli().cache)
    compare(rv)
    profiled(rv)
