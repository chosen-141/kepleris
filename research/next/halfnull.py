"""Conditional injection and sign-flipped noise test of the half-frequency component."""
from octave import design
from detest import sectors
import numpy as np
import pandas as pd

def experiment():
    rng=np.random.default_rng(270561)
    a=pd.read_csv('octave.csv').query("obs=='OGLE' and block==2")
    f=pd.read_csv('second.csv',index_col='name').f
    R=4096
    rows=[]
    for r in a.itertuples():
        direction=np.array([r.unit_cos,r.unit_sin])
        stats={size:[] for size in [2,5]}
        ratios=[]
        for j,d in sectors(r.name):
            t=d['t'];y=d['Y'][:,0].astype(float)
            X=design(t,f[r.name],r.freq)
            # Use ordinary least squares here. Remove primary and dominant terms only.
            H=np.linalg.pinv(X)
            coef=H@y
            amp=np.linalg.norm(coef[[21,25]])
            L=direction@H[-2:]/amp
            ratios.append(L@y)
            Z=X[:,:-2]
            err=y-Z@np.linalg.lstsq(Z,y,rcond=None)[0]
            # The fixed linear estimator gives the same answer for aggregated blocks
            # and for explicitly refitting every synthetic flux sample.
            injected=X[:,-2:]@direction*amp*r.ratio
            for size in stats:
                k=np.unique(np.floor(t/size),return_inverse=True)[1]
                signs=rng.choice([-1,1],(2*R,max(k)+1))
                null=signs@np.bincount(k,L*err)
                shift=L@injected
                assert np.isclose(shift,r.ratio)
                direct=H@(signs[0,k]*err+injected+Z@coef[:-2])
                assert np.isclose(direction@direct[-2:]/amp,null[0]+shift)
                stats[size].append(null)
        obs=np.median(ratios)
        for size,cols in stats.items():
            sample=np.median(cols,axis=0)
            threshold=np.quantile(sample[:R],.99)
            test=sample[R:]
            for fraction in [0,.25,.5,1]:
                x=test+fraction*r.ratio
                rows.append([r.name,size,len(cols),obs,threshold,fraction,r.ratio*fraction,R,sum(x>threshold),sum(x>=obs),*np.quantile(x,[.025,.5,.975])])
    df=pd.DataFrame(rows,columns='name days sectors observed threshold scale injected trials recovered ge_observed q025 median q975'.split())
    df.to_csv('halfnull.csv',index=False,float_format='%.9g')
    print(df.round(5).to_string(index=False))
if __name__=='__main__':experiment()
