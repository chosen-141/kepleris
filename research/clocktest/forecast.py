"""Illustrative future branch separation, not a prediction interval. Reference times HJD."""
from validate import *
from astropy.time import Time
def main():
    d,m=info()
    d['cycle']=d.cycle.astype(float)-.5*(d.name.str.endswith('314826')&(d.t<3300))
    z=pd.read_csv('periods.csv')
    rows=[]
    for n,r in m.iterrows():
        q,b,delay,res=reconstruct(d[d.name==n],r)
        g=z[(z.name==n)&(z.arc==3)&(z.K==5)]
        if not len(g):continue
        P=q[1];new=P+g.delta.values[0]/86400
        t,y,s=read(n)
        c=(t-q[0])/P
        for _ in range(4):c+=(t-q(c)-delay(t))/P
        a=(t>=9600)&(s<3*np.median(s)+.01)&(abs(y-np.median(y))<1.)
        k=round(np.median(c[a]))
        base=q(k)+delay(q(k))
        p=((t[a]-base)/new)%1
        w=1/(1+(s[a]/np.median(s[a]))**2)
        v=template(p,y[a]-np.median(y[a]),w,6)
        phase=(np.arange(4096)/4096+.5)%1-.5
        shift=phase[np.argmax(np.where(abs(phase)<.24,v[:-1],-np.inf))]
        for year in [2026,2027,2028]:
            target=Time(f'{year}-07-01').jd-2450000
            K=k+int(np.round((target-base)/new-shift))
            earlier=q(K)
            for _ in range(4):earlier=q(K)+delay(earlier)
            later=base+(K-k+shift)*new
            rows.append([n,year,K,earlier+2450000,later+2450000,24*(later-earlier),new,shift])
    f=pd.DataFrame(rows,columns='name year cycle historical local difference_h P_recent phase_anchor'.split())
    f.to_csv('forecast.csv',index=False,float_format='%.13g')
    print(f[(f.year==2027)&(f.name.isin(pd.read_csv('deep.csv').name))].round(6).to_string(index=False))
if __name__=='__main__':main()
