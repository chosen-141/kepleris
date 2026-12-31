from smc import targets
from timing import *
def phases(t,r):
    dt=(t-6000)/365.25
    f=np.pi/2-(r.omega6000+dt*2*np.pi/r.U)[:,None]+np.array([0.,np.pi])
    E=np.arctan2(np.sqrt(1-r.e**2)*np.sin(f),r.e+np.cos(f))
    z=(E-r.e*np.sin(E)-f)/(2*np.pi)
    return (r.offset+r.slope*dt)[:,None]+[0.,.5]+z-np.rint(z)
def test():
    sols=pd.read_csv('../priority/photometry.csv')
    out=[];q=[];meas=[]
    for n in targets:
        star=catalog().loc[code(n)]
        data=[]
        for f in sorted(V.glob(n+'-s*.summary')):
            s=int(f.stem.split('-s')[1])
            z=f.with_suffix('.npz')
            q.append([n,s,*map(float,f.read_text().split(',')),z.exists()])
            if not z.exists():continue
            d=np.load(z);t,Y,err=d['t'],d['Y'].astype(float),d['s']
            a=((t-star.E)/star.P)%1
            data.append(np.column_stack([t,a,Y,np.tile(1/err**2,(len(t),1))]))
            for r in sols[sols.name==code(n)].itertuples():
                pair=phases(t,r)
                X=np.exp(-.5*abs(delta(a[:,None],pair)/[r.wp,r.wq])**r.k)
                x=X@[1.,r.dq/r.dp];x-=x.mean()
                for j in range(4):
                    out.append([n,s,t.mean(),len(t),r.subset,r.k,r.model,j,r.U,np.mean(pair[:,1]-pair[:,0]),(x@Y[:,j])/err[j]**2,(x@x)/err[j]**2])
        if not data:continue
        ar=np.vstack(data);t,a=ar.T[:2]
        for lab,k in [('pre',t<9400),('mid',(t>9400)&(t<10457)),('late',t>10457)]:
            if sum(k)<500:continue
            for j in range(4):
                z=solve(n,t[k],a[k],a[k],ar[k,2+j],ar[k,6+j])[0]
                meas.append(dict(name=n,group=lab,ap=j,t=np.average(t[k],weights=ar[k,6+j]),n=k.sum(),**z))
    b=pd.DataFrame(meas)
    b.to_csv('smcgaps.csv',index=False,float_format='%.7g')
    print(b[b.ap==0]['name group t gap se d1 err1 d2 err2 bound'.split()].round(4).to_string(index=False))
    pd.DataFrame(q,columns='name sector raw center field err usable'.split()).to_csv('smcquality.csv',index=False)
    d=pd.DataFrame(out,columns='name sector time n training shape model ap U gap num den'.split())
    d[d.ap==0].to_csv('smcsector.csv',index=False,float_format='%.8g')
    sums=[]
    for key,a in d.groupby('name training shape model ap U'.split()):
        for label,u in [('all',a),('late',a[a.time>10457])]:
            if not len(u):continue
            sums.append([*key,label,len(u),sum(u.n),sum(u.num>0),np.average(u.gap,weights=u.den),u.num.sum()/np.sqrt(u.den.sum()),u.num.sum()/u.den.sum()])
    r=pd.DataFrame(sums,columns='name training k model ap U epoch sectors n pos forecast score loss'.split())
    r.to_csv('smcscore.csv',index=False,float_format='%.8g')
    print(r.query("ap==0 and training=='pre' and k==2").round(4).to_string(index=False))
if __name__=='__main__':test()
