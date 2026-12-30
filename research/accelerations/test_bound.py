"""Analytic identity checks and deterministic validation on eccentric Keplerian triples."""
from travel import *
import itertools
def simulate(seed=4251):
    # Unit relative semimajor axis and mean motion. Total gravitational parameter is one.
    rng=np.random.default_rng(seed)
    high=0;maxerr=0;allrat=[];maxv=0
    for _ in range(20):
        n=50000
        e=1-10.**rng.uniform(-4,0,n)
        q=rng.uniform(.005,.99999,n)
        c0=rng.uniform(-1,1,n)
        angle=rng.uniform(0,2*np.pi,n)
        cycles=rng.integers(1,2001,size=(2,n))
        b=10**rng.uniform(-6,-2,n)
        T=np.vstack([np.zeros(n),np.cumsum(b*cycles,axis=0)])
        M=(rng.uniform(-np.pi,np.pi,n)+T+np.pi)%(2*np.pi)-np.pi
        E=M+.85*e*np.sign(np.sin(M))
        for _ in range(14):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        err=np.max(abs(E-e*np.sin(E)-M))
        maxerr=max(err,maxerr)
        z=q*np.sqrt(1-c0*c0)*((np.cos(E)-e)*np.cos(angle)+np.sqrt(1-e**2)*np.sin(E)*np.sin(angle))
        dz=np.diff(z,axis=0)
        dt=np.diff(T,axis=0)
        p=b+dz/(cycles*1e4)
        w=cycles**(1/3);best=np.sum(w*p,axis=0)/w.sum(0)
        ratio=(abs(p[0]-p[1])*1e4/np.sum(1/w,axis=0))**3/(9*q*best**2)
        step=abs(dz)**3/(9*q*dt**2)
        assert np.max(ratio)<1 and np.max(step)<1 and err<1e-11
        allrat.extend(ratio)
        high=max(high,step.max());maxv=max(maxv,np.max(abs(dz/dt))/1e4)
    return {'simulations':len(allrat),'seed':seed,'maximum_Kepler_residual':maxerr,'max_floor_over_true_mass':max(allrat),'max_step_ratio':high,'max_interval_speed_over_c':maxv}
def audit():
    d=pd.read_csv('epochs.csv');M=pd.read_csv('mass.csv');rows=[]
    for m in M.itertuples():
        a=d[(d.target==m.target)&(d.h==m.h)&(d.arm==m.arm)]
        N=a.n.values;E=a.epoch.values
        val=minimum(E,N)
        assert np.isclose(val,m.solar,rtol=1e-5)
        # Check with a separate direct minimization of the larger two segment requirements.
        def cost(b):
            z=(np.diff(E)*SEC-np.diff(N)*b)*C_MS
            return np.max(abs(z)**3/(9*GM*(np.diff(N)*b)**2))
        y=np.diff(E)*SEC/np.diff(N)
        result=minimize_scalar(cost,bounds=(min(y),max(y)),method='bounded')
        assert abs(result.fun/val-1)<.0005
        if m.arm==0 and m.h==12:
            n=np.diff(N)
            for u,w in itertools.product([-1,0,1],repeat=2):
                k=np.r_[0,np.cumsum(n+[u,w])]
                rows.append(dict(target=m.target,delta1=u,delta2=w,solar=minimum(E,k)))
    pd.DataFrame(rows).to_csv('aliases.csv',index=False,float_format='%.10g')
    assert minimum(np.array([0.,15.,36.]),np.array([0,5,12]))==0
if __name__=='__main__':
    audit()
    result=simulate()
    Path('orbitcheck.json').write_text(json.dumps(result,indent=2)+'\n')
    print(result)
