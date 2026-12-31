"""Fit a common delay using only OGLE III and IV I. External data cannot change the ephemeris."""
from vault import targets,catalog,X,pd
from common import series,np
from timing import template,measure
from scipy.optimize import minimize_scalar
def design(t,T):
    x=(t-6500)/3652.5
    b=np.column_stack([x*0+1,x])
    if T==0:return b
    if T<0:return np.column_stack([b,x*x])
    return np.column_stack([b,np.cos(2*np.pi*(t-6500)/T),np.sin(2*np.pi*(t-6500)/T)])
def ephem(t,m,P,E,w,k=8):
    p=((t-E)/P)%1
    v=template(p,m,w,k)
    return p,v
def get(n):
    t,y,e=[np.r_[a,b]for a,b in zip(series(n,'3I'),series(n,'4I'))]
    a=(e<3*np.median(e)+.01)&(abs(y-np.median(y))<1.3)
    return t[a],y[a]-np.median(y[a]),e[a],1/(1+(e[a]/np.median(e[a]))**2)
def fit(t,y,e,T):
    A=design(t,T)
    B=A.T/(e**2+np.median(e)**2+.0008**2)
    c=np.linalg.solve(B@A,B@y)
    return c,y-A@c
def run():
    seed=pd.read_csv('cloud_test.csv',index_col=0)
    rows=[];result=[]
    for n in targets():
        r=catalog().loc[n];T=seed.loc[n].cycle
        t,y,e,w=get(n)
        p,v=ephem(t,y,r.P,r.E,w)
        groups=np.floor((t-100)/182.625)
        for h in [-1,0,1]:
            for k in sorted(set(groups)):
                j=groups==k
                if h>=0:j&=np.cos(2*np.pi*p)*(-1)**h>=0
                if j.sum()<13:continue
                u,a,b,s=measure(p[j],y[j],e[j],w[j],v,.16)
                if .25<a<2.5 and s<.026 and abs(u)<.155:rows.append([n,k,h,t[j].mean(),sum(j),u,s,a])
        d=pd.DataFrame([q for q in rows if q[0]==n],columns='name k h t count y e a'.split())
        z=d[d.h==-1]
        x,g,s=z.t.values,z.y.values,z.e.values
        def loss(T):
            u,v=fit(x,g,s,T)
            return np.sum(v*v/(s*s+np.median(s)**2+.0008**2))
        grid=np.linspace(.8*T,1.2*T,301)
        j=np.argmin([loss(l)for l in grid])
        T=minimize_scalar(loss,bounds=(grid[max(0,j-1)],grid[min(300,j+1)]),method='bounded').x
        for label,L in [('line',0),('quad',-1),('cycle',T)]:
            c,res=fit(x,g,s,L)
            v=np.pad(c,(0,4-len(c)))
            scores=[]
            for h in [0,1]:
                sub=d[d.h==h]
                dh=design(sub.t.values,L)@c
                off=sub.y.values-dh
                scores.extend([len(sub),np.std(off),np.corrcoef(sub.y.values,dh)[0,1]])
            result.append([n,r.P,r.E,label,L,len(z),*v,np.median(abs(res)),loss(L),*scores])
    a=pd.DataFrame(rows,columns='name bin half day count phase err scale'.split())
    a.to_csv('cloud_shifts.csv',index=False,float_format='%.8g')
    b=pd.DataFrame(result,columns='name P E model T bins const slope cos sin mae loss n0 scatter0 corr0 n1 scatter1 corr1'.split())
    b.to_csv('cloud_models.csv',index=False,float_format='%.12g')
    print(b[b.model=='cycle'][['name','T','bins','mae','corr0','corr1']].round(4).to_string(index=False))
if __name__=='__main__':run()
