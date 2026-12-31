"""Residual sign resampling for the change in systemic velocity. Conditional on one orbit."""
from orbits import D,np,pd,model
def run():
    rng=np.random.default_rng(4686);rows=[]
    for n,p0,P in [('OGLE-BLG-ECL-194940',5.91,.4654535),('OGLE-BLG-ECL-280041',8.84,.3709233)]:
        d=D[(D.name==n)&(D.error<.02)&(D.era!='4V')].sort_values('day')
        t=np.array([11588.,12684.])
        for deg in [1,2]:
            for ecc in [False,True]:
                info,fn,z=model(d,p0,deg,ecc,return_coeff=True)
                def delta(f,z):
                    v=lambda x:f(x)-np.vander((x-6000)/365.25,deg+1,increasing=True)@z[:deg+1]
                    return np.diff((v(t+.05)-v(t-.05))*299792.458*P/.1)[0]
                original=delta(fn,z)
                group=np.unique(np.floor((d.day.values-50)/730.5),return_inverse=True)[1]
                y=fn(d.day.values)
                draws=[];hits=0
                for j in range(512):
                    a=d.copy()
                    a.delay=y+(d.delay.values-y)*rng.choice([-1.,1.],size=group.max()+1)[group]
                    b,f,u=model(a,p0,deg,ecc,True,True)
                    hits+=int(b[1]>.799)
                    draws.append(delta(f,u))
                rows.append([n,deg,ecc,original,len(draws),hits,*np.quantile(draws,[.025,.5,.975]),sum(np.array(draws)<=0)])
                print(rows[-1],flush=True)
    pd.DataFrame(rows,columns='name degree eccentric delta draws high_e low median high nonpositive'.split()).to_csv('rvstress.csv',index=False,float_format='%.8g')
if __name__=='__main__':run()
