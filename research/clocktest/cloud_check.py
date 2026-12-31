"""Transfer scans to different passbands/epochs. Compare held-out groups with and without the I delay."""
from cloud import *
from timing import basis
def fit(t,m,s,p):
    a=(abs(m-np.median(m))<1.5)&(s<.18)
    t,m,s,p=t[a],m[a],s[a],p[a]
    if len(m)<42:return np.nan
    y=m-np.median(m)
    k=min(5,len(t)//22)
    D=basis(p,k)
    w=1/(1+(s/np.median(s))**2)
    g=np.floor((t-100)/115.)%4
    e=[]
    for j in set(g):
        b=g!=j
        if sum(b)<22:return np.nan
        H=D[b].T*w[b]
        c=np.linalg.solve(H@D[b]+.02*np.eye(2*k+1),H@y[b])
        e.extend(y[~b]-D[~b]@c)
    return np.sqrt(np.mean(np.minimum(np.array(e)**2,.5**2)))
def main():
    rows=[]
    for r in pd.concat([pd.read_csv(k+'_rank.csv')for k in ['cloud','other']]).itertuples():
        n=r.name
        a=phases(*series(n),r.P,r.E,115. if n[5:8]=='SMC' else 182.625)
        a=a[a[:,2]<.025]
        t,y,s=a[:,:3].T
        w=1/np.hypot(s,np.median(s)*.5+.0008)
        def design(u):
            x=(u-t.mean())/np.ptp(t)
            return np.column_stack([1+0*x,x,np.cos(2*np.pi*u/r.period),np.sin(2*np.pi*u/r.period)])
        D=design(t)
        solve=lambda B:np.linalg.lstsq(B*w[:,None],np.unwrap(y,period=.5)*w,rcond=None)[0]
        c=solve(D);b=solve(D[:,:2])
        row=[n,r.P,r.period,r.amp,(r.amp*r.P*86400/499.005)**3/(r.period/365.25)**2]
        for band in ['4I','4V','3I']:
            u,m,e=series(n,band)
            if not len(u):row.extend([0,np.nan,np.nan,np.nan]);continue
            p=((u-r.E)/r.P)%1
            A=design(u)
            row.extend([len(u),fit(u,m,e,p),fit(u,m,e,p-A[:,:2]@b),fit(u,m,e,p-A@c)])
        rows.append(row)
    d=pd.DataFrame(rows,columns=['name','P','cycle','amp','mass_function']+[x+b for b in ('4I','4V','3I')for x in ('n','raw','linear','wave')])
    d.to_csv('cloud_test.csv',index=False,float_format='%.8g')
    for b in ['4I','4V','3I']:
        k=d['wave'+b]/d['linear'+b];print(b,k.notna().sum(),(k<1).sum(),(k<.95).sum(),k.median())
    a=d[(d.wave4V<.95*d.linear4V)&(d.wave3I<.95*d.linear3I)]
    print(len(a),a[['name','mass_function','cycle']].head(10))
if __name__=='__main__':main()
