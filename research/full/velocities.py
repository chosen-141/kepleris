"""Fixed-phase radial velocity check. No free orbital period or phase."""
import numpy as np,pandas as pd,json,sys
from pathlib import Path
from scipy.stats import chi2
root=Path(sys.argv[1])
out=Path(__file__).parent
raw=(root/'cafe').read_text().splitlines()
assert any('JD-2456000' in l for l in raw)
a=np.array([list(map(float,l.split())) for l in raw if '\t3728\t' in l])
assert len(a)==40
nights=np.floor(a[:,2]).astype(int)
t=a[:,2]+1167.
P=5.546083089
phase=((t-133.50348)/P)%1
u=-np.sin(2*np.pi*phase)
rv=a[:,4]
err=a[:,5:7].mean(1)
w=err**-2
night=[]
for n in np.unique(nights):
    m=nights==n
    v=w[m]/w[m].sum()
    night.append([n,m.sum(),v@t[m],v@u[m],v@rv[m],1/np.sqrt(w[m].sum()),np.ptp(rv[m])])
d=pd.DataFrame(night,columns='night n JD_minus2454833 minus_sin rv error range'.split())
d.to_csv(out/'nightly.csv',index=False,float_format='%.8g')
def fit(x,y,err):
    w=1/err**2
    xc=x-np.average(x,weights=w)
    k=np.dot(w*xc,y)/np.dot(w*xc,xc)
    sigma=1/np.sqrt(np.dot(w*xc,xc))
    gamma=np.average(y-k*x,weights=w)
    chisq=np.sum(w*(y-gamma-k*x)**2)
    return np.array([gamma,k,sigma,chisq,chi2.sf(chisq,len(x)-2)])
x,y,e=d[['minus_sin','rv','error']].values.T
rng=np.random.default_rng(3472)
results=[]
for added in [0,2,4,6]:
    s=np.hypot(e,added)
    full=fit(x,y,s)
    omit=np.array([fit(x[m],y[m],s[m]) for i in range(len(x)) if (m:=np.arange(len(x))!=i).any()])
    idx=rng.integers(len(x),size=(30000,len(x)))
    xx,yy,ww=x[idx],y[idx],1/s[idx]**2
    xx-=((xx*ww).sum(1)/ww.sum(1))[:,None]
    kk=(xx*yy*ww).sum(1)/(xx*xx*ww).sum(1)
    results.append([added,*full,*np.percentile(kk,[2.5,97.5]),omit[:,1].min(),omit[:,1].max()])
    if added==0:print(d.assign(k_excluding=omit[:,1]).round(3).to_string(index=False))
r=pd.DataFrame(results,columns='floor_kms gamma K sigma chisq p_gof low high min_omit max_omit'.split())
r.to_csv(out/'rv.csv',index=False,float_format='%.8g')
print(r)
# Sensitivity to asymmetric errors, heavy tails and disagreement between nights.
from scipy.optimize import minimize
from scipy.special import gammaln
from scipy.stats import t as student
models=[]
for name in ['symmetric','split','t4','split-t4']:
    for subset in ['all','remove_354','remove_498','remove_559']:
        mask=np.ones(len(rv),bool) if subset=='all' else nights!=int(subset.split('_')[1])
        def loss(par):
            mu,k=par
            r=(mu+k*u)-rv
            se=np.where(r>0,a[:,5],a[:,6]) if 'split' in name else err
            chi=(r/se)**2
            cost=2.5*np.log1p(chi/4) if 't4' in name else chi/2
            return cost[mask].sum()
        op=minimize(loss,[-50,2],method='Nelder-Mead')
        models.append([name,subset,*op.x,op.fun])
pd.DataFrame(models,columns=['likelihood','subset','gamma','K','loss']).to_csv(out/'sensitivity.csv',index=False,float_format='%.7g')
