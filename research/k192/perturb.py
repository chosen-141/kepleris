"""Newtonian timing sensitivity thought experiment. These masses are NOT fits."""
from locate import clocks
import pandas as pd,numpy as np
from scipy.integrate import solve_ivp
from itertools import combinations
G=(2*np.pi/365.2569)**2 # AU, solar mass and days
EM=1/332946
MS=.947
masses={'b':8,'c':7,'d':1,'A':1,'B':1,'C':1}
start=100
def run(group,trial=1,tol=2e-11):
    periods=clocks()
    p,e,_,_=np.array([periods[k] for k in group]).T
    m=np.r_[MS,EM*np.array([masses[k] if k.islower() else trial for k in group])]
    n=2*np.pi/p
    r=(G*(MS+m[1:])/n**2)**(1/3)
    ph=(start-e)*n
    z=np.column_stack((r*np.cos(ph),r*np.sin(ph),-r*n*np.sin(ph),r*n*np.cos(ph)))
    z=np.vstack((np.zeros(4),z)); z-=np.average(z,weights=m,axis=0)
    def eq(t,y):
        a=y.reshape(-1,4)
        d=a[None,:,:2]-a[:,None,:2]
        dd=np.einsum('ijk,ijk->ij',d,d)+np.eye(len(m))
        acc=np.einsum('ijk,ij->ik',d,G*m/dd**1.5)
        return np.column_stack((a[:,2:],acc)).ravel()
    def transit(i):
        def f(t,y):return y[4*i+1]-y[1]
        f.direction=1
        return f
    s=solve_ivp(eq,[start,1640],z.ravel(),method='DOP853',rtol=tol,atol=tol*.01,events=[transit(j) for j in range(1,len(m))])
    assert s.success
    return dict(zip(group,s.t_events))
def lin(x,y,sigma=1):
    M=np.column_stack([x*0+1,x-x.mean()])/np.broadcast_to(sigma,(len(x),))[:,None]
    return y-sigma*(M@np.linalg.lstsq(M,y/sigma,rcond=None)[0])
def main():
    periods=clocks()
    t=pd.read_csv('../newplanets/observed192.csv').query('usable==True')
    base=run('dbc')
    check=run('dbc',tol=1e-12)
    rows=[];rem=[];md=[]
    for k in ['b','c']:
        f=t[t.KOI=={'b':584.01,'c':584.02}[k]]
        sig=f['e_O-C'].values
        oc=f['O-C'].values
        times=f.bkjd.values
        idx=np.abs(base[k][None,:]-times[:,None]).argmin(axis=1)
        assert np.max(abs(base[k][idx]-times))<.8
        jitter=lin(times,(check[k][idx]-base[k][idx])*1440,sig)
        rem.append([k,len(f),np.median(sig),np.std(lin(times,oc,sig)),max(abs(jitter))])
    for name,trial in [('A',1),('C',1),('B',.3),('B',1),('B',3),('B',10),('BA',1),('BC',1)]:
        current=run('dbc'+name,trial)
        for k in 'bc':
            f=t[t.KOI=={'b':584.01,'c':584.02}[k]]
            sig=f['e_O-C'].values
            times=f.bkjd.values
            idx=np.abs(base[k][None,:]-times[:,None]).argmin(axis=1)
            change=lin(times,(current[k][idx]-base[k][idx])*1440,sig)
            assert np.max(abs(current[k][idx]-times))<.8
            rows.append([name,trial,k,len(f),np.std(change),max(abs(change)),np.linalg.norm(change/sig)])
        if trial==1:
            for a,b in combinations('dbc'+name,2):
                aa,ab=np.array([(G*MS*(periods[k][0]/(2*np.pi))**2)**(1/3) for k in [a,b]])
                md.append([name,a,b,abs(ab-aa)/((ab+aa)/2)/(((masses[a]+masses[b])*EM/(3*MS))**(1/3))])
    md.append(['AC','C','A',2*abs((periods['A'][0]/periods['C'][0])**(2/3)-1)/((periods['A'][0]/periods['C'][0])**(2/3)+1)/(2*EM/(3*MS))**(1/3)])
    for f,x,cols in [('timing',rows,'added assumed_each_earth monitored n rms_min max_abs_min ideal_snr'),('precision',rem,'planet n median_se_min rms_oc_min difference_solver_min'),('spacing',md,'added inner outer mutual_hill')]:
        a=pd.DataFrame(x,columns=cols.split());print(a.round(4).tail(8))
        a.to_csv(f+'.csv',index=False,float_format='%.8g')
if __name__=='__main__':main()
