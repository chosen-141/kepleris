"""Conditional light-travel-time interpretation of two bulge timing curves."""
from coherence import D, design, train, np,pd
from scipy.optimize import least_squares,brentq
def basis(t,p,e,phi,degree):
    a=2*np.pi*(t-6000)/(365.25*p)+phi
    E=a.copy()
    for j in range(10):E-=(E-e*np.sin(E)-a)/(1-e*np.cos(E))
    return np.column_stack([design(t,0,degree),np.cos(E)-e,np.sqrt(1-e**2)*np.sin(E)])
def model(d,p0,degree,ecc,short=False,return_coeff=False):
    t=d.day.values;y=d.delay.values
    w=1/np.hypot(.002,d.error.values)
    def full(v):
        p,e,phi=v if ecc else [v[0],0,0]
        X=basis(t,p,e,phi,degree)
        z=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]
        return (X@z-y)*w,z,lambda u:basis(u,p,e,phi,degree)@z
    opts=[]
    for phi in (np.arange(0,6,.95 if not short else 2) if ecc else [0]):
        start=[p0,.25,phi] if ecc else [p0]
        lo=[.75*p0,0.,-7.][:len(start)];hi=[1.25*p0,.8,13.][:len(start)]
        opts.append(least_squares(lambda v:full(v)[0],start,bounds=(lo,hi)))
    b=min(opts,key=lambda r:r.cost)
    r,z,pred=full(b.x)
    result=[b.x[0],b.x[1] if ecc else 0.,np.linalg.norm(z[-2:]),np.sqrt(r@r/(w@w)),b.success],pred
    return (*result,z) if return_coeff else result
def run():
    a=pd.read_csv('blg3_top.csv',index_col=0)
    rows=[];fore=[];cuts=[]
    for n,p0 in [('OGLE-BLG-ECL-194940',5.91),('OGLE-BLG-ECL-280041',8.84)]:
        P=a.loc[n,'P']
        d=D[(D.name==n)&(D.error<.02)&(D.era!='4V')].sort_values('day')
        recent=d[d.era!='2I'];older=d[d.era=='2I']
        for degree in [1,2]:
            for ecc in [False,True]:
                for label,b,test in [('old',recent,older),('late',recent.iloc[:-5],recent.iloc[-5:]),('all',d,None)]:
                    info,fn=model(b,p0,degree,ecc)
                    out=np.mean((fn(test.day.values)-test.delay.values)**2)**.5 if test is not None else np.nan
                    l=info[2]*P*86400;au=l/499.004784
                    mass=au**3/info[0]**2
                    m3=brentq(lambda m:m**3/(2+m)**2-mass,0,100)
                    rows.append([n,label,degree,ecc,len(b),*info,out,l,au,mass,m3])
                    if label=='all':
                        for day in range(500,12401,20):
                            fore.append([n,degree,ecc,day,fn(np.array([day]))[0]])
        for i in range(len(d)):
            b=d.drop(d.index[i])
            for deg in [1,2]:
                info,fn=model(b,p0,deg,True,True)
                cuts.append([n,d.iloc[i].day,deg,*info,d.iloc[i].delay-fn(np.array([d.iloc[i].day]))[0]])
    pd.DataFrame(rows,columns='name test degree eccentric n period e amp rms success test_rms seconds au mass_function edge_if_2'.split()).to_csv('orbits.csv',index=False,float_format='%.9g')
    pd.DataFrame(cuts,columns='name day degree period e amp rms success error'.split()).to_csv('dropyear.csv',index=False,float_format='%.9g')
    q=pd.DataFrame(fore,columns='name degree eccentric day delay'.split())
    for i,n in enumerate(q.name.unique()):
        q[q.name==n].to_csv('forecast'+str(i)+'.csv',index=False,float_format='%.9g')
if __name__=='__main__':run()
