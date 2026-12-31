"""Sensitivity to serially correlated timing noise, across a selected panel."""
from coherence import D,pd,np
def run(late=False):
    rng=np.random.default_rng(28731+int(late))
    trials=8192;rows=[]
    for length in [0,1,3,8]:
        mx=np.zeros(trials);records=[]
        for n in sorted(pd.read_csv('waves.csv').name):
            d=D[(D.name==n)&D.era.isin(['3I','4I'])&(D.error<.02)].sort_values('day')
            if late:d=d[d.era=='4I']
            if len(d)<10:continue
            t=(d.day.values-6000)/365.25
            y=np.unwrap(d.delay.values,period=.5)
            # 0.015 cycles is a reference red-noise scale. Total variance cancels in R2.
            C=np.diag((d.error.values/.015)**2+(.002/.015)**2)
            C+=np.exp(-abs(t[:,None]-t)/length) if length else np.eye(len(t))
            A=np.linalg.inv(np.linalg.cholesky(C))
            q=np.linalg.qr(A@np.vander(t,3),mode='complete')[0][:,3:]
            Z=q.T@A
            freq=np.linspace(1/25,1/2.2,161)
            phase=t[:,None]*2*np.pi*freq
            X=np.stack([Z@np.cos(phase),Z@np.sin(phase)],axis=2).transpose(1,0,2)
            R=np.linalg.qr(X)[0].transpose(0,2,1).reshape(2*len(freq),-1)
            v=np.column_stack([Z@y,rng.normal(size=(Z.shape[0],trials))])
            v/=np.linalg.norm(v,axis=0)
            perf=np.sum((R@v).reshape(len(freq),2,-1)**2,axis=1)
            s=perf.max(axis=0)
            mx=np.maximum(mx,s[1:])
            records.append([n,length,len(t),1/freq[np.argmax(perf[:,0])],s[0],trials,sum(s[1:]>=s[0])])
        for r in records:rows.append(r+[sum(mx>=r[4])])
    pd.DataFrame(rows,columns='name tau n period r2 draws local_ge family_ge'.split()).to_csv('null_late.csv' if late else 'nullwaves.csv',index=False,float_format='%.9g')
if __name__=='__main__':run()
if __name__=='__main__':run(True)
