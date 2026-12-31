"""Challenge revised periods with multiple constrained models and score by time block."""
import photometry as p
import numpy as np,pandas as pd
C=p.C.copy()
base=pd.read_csv('photometry.csv')
names=base.name.unique()
avg=[]
for name in names:
    s=p.D[p.D.name==name].iloc[0]
    t,phase,y,err,g=a=p.get(name)
    b=base[(base.name==name)&(base.subset=='pre')&(base.k==2)]
    def z(r):
        return r['offset slope e omega6000 U wp wq dp dq c3 c4'.split()].to_numpy(float)
    free=z(b[b.model=='free'].iloc[0])
    pred=p.flux(a,free,2)
    for level in [-3,-1,0,1,3]:
        if level:
            p.C=C.copy()
            p.C.loc[(p.C.name==name)&(p.C.model=='fixed'),'U']=s.U_pub+level*s.Uerr
            trial=p.run(name,'pre',2)[1]
            r=pd.Series(trial)
        else:r=b[b.model=='fixed'].iloc[0]
        q=p.flux(a,z(r),2)
        choose=(g==1)&(t>=9000)
        bins=np.floor((t-9000)/60).astype(int)
        gain=[]
        for j in np.unique(bins[choose]):
            M=choose&(bins==j)
            if sum(M)<30:continue
            def loss(mu):
                dif=y[M]-mu[M]
                return np.mean((dif-dif.mean())**2)
            gain.append(loss(q)-loss(pred))
        avg.append([name,level,r.U,r.success,r.late_corr,r.late_rms,b[b.model=='free'].iloc[0].late_rms,len(gain),sum(np.array(gain)>0),np.median(gain)])
        pd.DataFrame(avg,columns='name offsets U success fixed_corr fixed_rms free_rms blocks free_better median_MSE_gain'.split()).to_csv('stress.csv',index=False,float_format='%.9g')
