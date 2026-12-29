"""Eccentricity scenario and clock specificity for the seven Gaia eclipsing systems."""
from profiles import *
from scipy.optimize import brentq
def estimate():
    # difference in mean anomalies between opposite central conjunctions
    def phase(e,w):
        def mean(f):
            E=2*np.arctan2(np.sqrt(1-e)*np.sin(f/2),np.sqrt(1+e)*np.cos(f/2))
            return E-e*np.sin(E)
        return ((mean(1.5*np.pi-w)-mean(.5*np.pi-w))/(2*np.pi))%1
    row=pd.read_csv('gaia.csv').query('k1==5866104').iloc[0]
    f=(row.BKJD2-row.BKJD)/row.K_days
    a=[]
    for ratio in [1.,1.5,row.H2/row.H,2.5]:
        # Equal central chord, velocity changes between conjunctions
        s=(ratio-1)/(ratio+1)
        c=brentq(lambda c:phase(np.hypot(c,s),np.arctan2(s,c))-f,0,np.sqrt(.999**2-s**2))
        a.append([f,ratio,c,s,np.hypot(c,s),np.degrees(np.arctan2(s,c))])
    pd.DataFrame(a,columns='second_phase duration_ratio ecosw esinw e omega_deg'.split()).to_csv('eccentric.csv',index=False,float_format='%.9g')
def folded():
    values=[]
    for r in collect().query('period>0').itertuples():
        d=readings(r.source)
        for label,v in [('clean',d[(d.GrVFlag==0)&(d.noisyFlag==0)]),('all',d)]:
            k=0
            for z in v.nlargest(6,'Gmag').itertuples():
                p,e,h,f,g=get_eph(r)
                k+=1
                values.append([r.k1,label,k,z.bk,z.Gmag,z.Gmag-v.Gmag.median(),z.GrVFlag,z.noisyFlag,24*delta(z.bk,p,e),24*delta(z.bk,p,f),z.RPmag-v.RPmag.median(),z.BPmag-v.BPmag.median(),(z.bk/r.period)%1])
    pd.DataFrame(values,columns='k1 sample rank bk G dG GrVFlag noisyFlag primary_hrs second_hrs dRP dBP alt_phase'.split()).to_csv('extrema.csv',index=False,float_format='%.11g')
if __name__=='__main__':estimate();folded()
