"""Retrospective cross-prediction of slowly rotating second-harmonic coefficients."""
from orbit import *
from scipy.optimize import minimize_scalar
from scipy.stats import binomtest
t,q,y,a=np.load(root/'residual.npy').T
ph=(t-t0)/P
m=abs(ph-np.rint(ph))*P>.12
known=np.column_stack([np.ones(len(t)),*[series(t,i/P) for i in range(1,4)]])
def tune(mask,z):
    # Search on training data only. Project out the fixed orbital regression.
    tt=t[mask]
    W=known[mask]
    r=z[mask]-W@np.linalg.lstsq(W,z[mask],rcond=None)[0]
    freq=np.linspace(2/P-.012,2/P+.012,1201)
    power=LombScargle(tt,r).power(freq,method='fast')
    guess=freq[np.argmax(power)]
    def objective(f):
        A=series(tt,f)
        A-=W@np.linalg.lstsq(W,A,rcond=None)[0]
        return -np.linalg.norm(A@np.linalg.lstsq(A,r,rcond=None)[0])**2
    return minimize_scalar(objective,bounds=(guess-.0006,guess+.0006),method='bounded',options={'xatol':1e-10}).x
table=[];pred=[]
for flux,z in [('PDC',y),('SAP',a)]:
    for first in [True,False]:
        train=m&((q<=9)==first)
        test=m&~train
        g=tune(train,z)
        for name,freq in [('orbital',None),('orbital+catalogue',2/EB),('orbital+free',g)]:
            w=known if freq is None else np.column_stack([known,series(t,freq)])
            b=fit(w,z,train)
            yh=w@b
            err=(z-yh)**2
            table.append([flux,int(first),name,freq,*b[1:5],np.sqrt(err[train].mean()),np.sqrt(err[test].mean())])
            for seg in np.unique(q[test]):
                u=(q==seg)&test
                measured=fit(known,z,u)
                projected=fit(known,yh,u)
                pred.append([flux,seg,name,err[u].mean(),*measured[3:5],*projected[3:5]])
pd.DataFrame(table,columns='flux train_early model extra_f c1 s1 c2 s2 train_rms test_rms'.split()).to_csv(out/'forecast.csv',index=False,float_format='%.10g')
df=pd.DataFrame(pred,columns='flux q model mse c2 s2 pred_c2 pred_s2'.split())
df.to_csv(out/'projection.csv',index=False,float_format='%.9g')
print(df.pivot(index=['flux','q'],columns='model',values='mse').groupby(level=0).mean())
