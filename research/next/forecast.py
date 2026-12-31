"""Generate heliocentric conjunction predictions including timing drift. No visibility assumptions."""
from audit import table as rd
import numpy as np,pandas as pd
from scipy.optimize import minimize_scalar
from astropy.time import Time
def distances(t,r,Q):
    dt=(t-6000)/365.25
    w=r.omega+2*np.pi*dt/r.U
    M=2*np.pi*((t-Q.E)/Q.P-r.b-r.a*dt-r.quad*dt**2)+np.pi/2-w
    E=np.copy(M)
    for _ in range(8):E-=(E-r.e*np.sin(E)-M)/(1-r.e*np.cos(E))
    y=np.sqrt(1-r.e*r.e)*np.sin(E);x=np.cos(E)-r.e
    return (x*np.cos(w)-y*np.sin(w))**2+((x*np.sin(w)+y*np.cos(w))*np.cos(np.deg2rad(r.i)))**2
def pair(t,r,Q):
    g=np.linspace(t-.32*Q.P,t+.85*Q.P,600)
    d=distances(g,r,Q)
    i=np.where((d[1:-1]<d[2:])&(d[1:-1]<d[:-2]))[0]+1
    assert len(i)==2,(r.name,t,i)
    return [minimize_scalar(lambda u:distances(g[j]+u,r,Q),bounds=(-.008,.008),method='bounded',options={'xatol':1.e-9}).x+g[j]for j in i]
def run():
    z=rd('robustness');x=rd('catalog');a=[]
    for n,r in z.groupby('name'):
        label=x[x.name.str.endswith(r.name.iloc[0][1:])&x.name.str.startswith('OGLE-'+n[0])].iloc[0]
        ref={'B116892':10001.4847,'L07352':10000.2149,'L14013':10001.9779,'S04686':10001.917,'S02454':10000.1054,'S05247':10001.7056}
        from types import SimpleNamespace
        Q=SimpleNamespace(P=label.period,E=ref[n])
        for t0 in [11480.,11700.,12000.,12400.]:
            epoch=int(np.ceil((t0-Q.E)/Q.P))
            t=epoch*Q.P+Q.E
            y=np.array([pair(t,v,Q)for v in r.itertuples()])
            b=y[0];dt=(y[:,1]-y[:,0])/Q.P
            a.append([label['name'],epoch,*b,*y.min(0),*y.max(0),dt[0],dt.min(),dt.max(),Time(b[0]+2450000,format='jd').iso[:10]])
    pd.DataFrame(a,columns='name orbit primary secondary p_min s_min p_max s_max gap low high approximate_day'.split()).to_csv('forecast.csv',float_format='%.10f',index=False)
if __name__=='__main__':run()
