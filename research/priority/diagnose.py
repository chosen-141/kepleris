"""Test published clocks against measured separations. HJD minus 2450000, Julian years."""
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import least_squares
R=Path('../accelerations')

def gap(t,t0,e,w,u,inc=90):
    """Difference in mean anomaly of two sky-projected minima. Keplerian within orbit."""
    om=np.deg2rad(w)+(np.asarray(t)-t0)*2*np.pi/(365.25*u)
    c=np.sin(np.deg2rad(inc))**2
    def conj(side):
        f0=side*np.pi/2-om
        x=0
        for _ in range(5):
            f=f0+x
            a=1-c*np.cos(x)**2
            b=1+e*np.cos(f)
            h=c*np.cos(x)*np.sin(x)
            g=h*b+a*e*np.sin(f)
            der=c*np.cos(2*x)*b+h*e*np.sin(f)+a*e*np.cos(f)
            x=x-g/der
        f=f0+x
        E=np.arctan2(np.sqrt(1-e**2)*np.sin(f),e+np.cos(f))
        return E-e*np.sin(E)
    return ((conj(-1)-conj(1))/(2*np.pi))%1

def test():
    d=pd.read_csv('matches.csv')
    # Detailed test of three largest relative period conflicts and Z20 sparse matches
    inc={'02454':77.6,'05247':79.1,'04686':79.0,'14013':81.27,'18077':82.54,'19727':84.50,'22455':79.54}
    rows=[]
    points=[]
    for k in [2,3]:
        a=pd.concat([pd.read_csv(R/(f'turn{k}.csv')),pd.read_csv(R/'sparse_times.csv')])
        b=pd.read_csv(R/'sparse_stress.csv')
        for tag,i in inc.items():
            name=('OGLE-SMC-ECL-' if tag.startswith('0') else 'OGLE-LMC-ECL-')+tag
            s=d[d.name==name].iloc[0]
            x=a[(a.k==k)&(a.name==name)&a.good].copy().sort_values('t')
            if len(x)<3:continue
            y=b[(b.k==k)&(b.name==name)&(b.block=='late')]
            if len(y) and max(x.t)<9300:
                x=pd.concat([x,y])
            t=x.t.to_numpy()
            v=x.sep.to_numpy()
            se=np.hypot(x.se.to_numpy(),.003)
            p=gap(t,s.epoch,s.e_pub,s.omega,s.U_pub,i)
            early=t<9000
            if len(v[early])<3:continue
            flip=np.mean((p[early]-v[early])**2)>np.mean((1-p[early]-v[early])**2)
            if flip:p=1-p
            zerow=s.omega+180*flip
            for j in range(len(t)):
                points.append([name,k,x.iloc[j].block,x.iloc[j].good,t[j],v[j],se[j],p[j],v[j]-p[j]])
            for pre,keep in [('pre',early),('good',x.good.to_numpy()),('all',np.ones(len(t),bool))]:
                if pre=='all' and x.good.all():continue
                if sum(keep)<3:continue
                for z in [i,90]:
                    def residual(q):
                        return ((gap(t,s.epoch,*q,z)-v)/se)[keep]
                    for model in ['fixed','free']:
                        if model=='fixed':
                            sol=least_squares(lambda q:residual([*q,s.U_pub]),[s.e_pub,zerow],bounds=([0,zerow-135],[.72,zerow+135]))
                            e,w=sol.x
                            u=s.U_pub
                        else:
                            sol=least_squares(residual,[s.e_pub,zerow,s.U_pub if pre=="pre" or not np.isfinite(s.U) else s.U],
                                           bounds=([0,zerow-135,12],[.72,zerow+135,450]))
                            e,w,u=sol.x
                        pred=gap(t,s.epoch,e,w,u,z)
                        future=gap(np.array([11000.,11700.,12400.]),s.epoch,e,w,u,z)
                        rms=lambda x:np.sqrt(np.mean(x*x))
                        rows.append([name,k,pre,z,sum(keep),flip,model,e,w%360,u,2*sol.cost,rms((pred-v)[keep]),
                                     t[-1],p[-1],pred[-1],v[-1],*future])
    a=pd.DataFrame(rows,columns='name k subset inc n flip model e w U chi2 rms lasttime prior_last fitted_last observed_last gap11000 gap11700 gap12400'.split())
    a.to_csv('comparison.csv',index=False,float_format='%.9g')
    pd.DataFrame(points,columns='name k block good t observed sigma prior difference'.split()).to_csv('points.csv',index=False,float_format='%.9g')
    print(a[(a.k==2)&(a.inc!=90)&(a.subset!='pre')].drop(columns=['gap11000','gap12400','lasttime']).round(4).to_string(index=False))
if __name__=='__main__':
    test()
