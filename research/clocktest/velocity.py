"""Conditional radial velocity and long-baseline sensitivity. Same exposure pairs share one season."""
import numpy as np,pandas as pd
from scipy.optimize import least_squares,minimize_scalar
from astropy.time import Time
def orbit(t,p):
    T,e,phi=p
    m=2*np.pi*(t-6500)/T+phi
    E=m.copy()
    for _ in range(9):E-=(E-e*np.sin(E)-m)/(1-e*np.cos(E))
    return np.column_stack([np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)])
def solve(x,y,se,b,T,deg,ecc):
    A=np.column_stack([np.vander((x-6500)/3652.5,deg+1),b])
    w=1/np.hypot(se,np.median(se))
    def f(p,full=False):
        B=np.column_stack([A,orbit(x,p)])
        c=np.linalg.lstsq(B*w[:,None],w*y,rcond=None)[0]
        if full:return c[-2:],y-B@c
        return w*(y-B@c)
    v=minimize_scalar(lambda P:np.linalg.norm(f((P,0.,0.))),bounds=(.92*T,1.08*T),method='bounded')
    p=(v.x,0.,0.)
    if ecc:
        opts=[least_squares(f,(v.x,.13,r),bounds=([.85*T,0,-12],[1.15*T,.7,12]),max_nfev=200)for r in [0,1.57,3.14,4.71]]
        p=min(opts,key=lambda z:z.cost).x
    c,res=f(p,True)
    return p,c,res
def run():
    data=pd.read_csv('cloud_shifts.csv').query('half==-1')
    old=pd.read_csv('historical.csv')
    ref=pd.read_csv('cloud_models.csv').query("model=='cycle'")
    days=np.array([Time(f'{year}-01-15').jd-2450000 for year in range(2027,2035)])
    rows=[];leave=[]
    for n in ref.name:
        if not n.endswith(('20642','05057','02828')):continue
        c=ref[ref.name==n].iloc[0]
        d=data[data.name==n]
        M=old[old.name==n].groupby('k')[['day','observed','err']].mean()
        for mode in ['ogle','combined','separate']:
            if not len(M) and mode=='combined':continue
            x,y,s=[d[k].values for k in ['day','phase','err']]
            if mode!='ogle':
                x,y,s=np.r_[M.day,x],np.r_[M.observed,y],np.r_[M.err,s]
            y=y*c.P*86400;s=s*c.P*86400
            b=np.zeros((len(x),0))
            if mode=='separate':
                b=(x<5200)[:,None]
                if len(M):b=np.column_stack([b,x<1800])
            for deg in [1,2]:
                for ecc in [False,True]:
                    p,z,res=solve(x,y,s,b,c['T'],deg,ecc)
                    f=lambda t:orbit(t,p)@z
                    gamma=(f(days+.05)-f(days-.05))/.1*299792.458/86400
                    amp=np.linalg.norm(z)
                    K=2*np.pi*amp*299792.458/86400/p[0]/np.sqrt(1-p[1]**2)
                    rows.append([n,mode,deg,ecc,len(x),*p,*z,amp,K,np.median(abs(res)),*gamma])
                    if mode=='separate' and deg==1 and not ecc:
                        for i in range(len(x)):
                            g=np.arange(len(x))!=i
                            v,u,_=solve(x[g],y[g],s[g],b[g],c['T'],1,False)
                            leave.append([n,x[i],v[0],np.linalg.norm(u)])
    d=pd.DataFrame(rows,columns='name mode degree eccentric bins period e phi cx cy delay K_kms mae'.split()+[str(i)for i in range(2027,2035)])
    d.to_csv('velocity.csv',index=False,float_format='%.9g')
    a=pd.DataFrame(leave,columns='name omitted period delay'.split())
    a.to_csv('cloud_leave.csv',index=False,float_format='%.9g')
    for n,g in d.groupby('name'):
        print(n,g[['period','K_kms','e','mae']].agg(['min','max']).round(2))
        A=g.iloc[:,-8:].values
        h=np.median(A,axis=0);i=h[:3].argmin();j=h[i+1:i+5].argmax()+i+1
        v=A[:,j]-A[:,i]
        print(2027+i,2027+j,np.round([min(v),np.median(v),max(v)],1))
if __name__=='__main__':run()
