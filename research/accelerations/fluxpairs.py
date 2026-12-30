"""Independent flux-domain fits in temporal segments, allowing changing eclipse depths."""
from multiples import *
def collect(r,k):
    name=r['name']
    R=catalog().loc[name]
    t,y,s=series(name,k if k in ['3I','4V']else '4I')
    select={'early':t<7000,'middle':(t>=7000)&(t<9000),'later1':(t>=9000)&(t<10050),'later2':t>=10050,'late':t>=9000,'train':t<9000}
    if k in select:
        j=select[k];t=t[j];y=y[j];s=s[j]
    if len(t)<120:return
    F=10**(-.4*(y-np.median(y)))
    s=s*F
    w=1/(s*s+max(.006,np.median(s))**2);w/=w.mean()
    p=(t-R.E)/R.P
    q=(t-r['ref'])/r.trialP
    ns=np.arange(1,9)
    X=np.column_stack((basis(p,1,ns),basis(q,1,ns),np.ones(len(t))))
    w0=w.copy()
    for _ in range(4):
        Z=X.T*w
        B=Z@X+.05*np.eye(X.shape[1]);B[-1,-1]-=.05
        b=np.linalg.solve(B,Z@F);err=F-X@b
        w=w0*np.minimum(1.,4*max(.004,1.4826*np.median(abs(err)))/np.maximum(1e-9,abs(err)))
    if np.linalg.cond(B)>200:return
    g=np.unique(np.floor(t/15),return_inverse=True)[1]
    # Clustered wild residual resampling around the two independently fitted waveforms.
    J=np.linalg.solve(B,np.array([np.bincount(g,c*err)for c in Z]))
    rng=np.random.default_rng(1408)
    beta=np.vstack((b,b+(rng.choice([-1.,1.],(512,J.shape[1]))@J.T)*np.sqrt(len(t)/(len(t)-len(b)))))
    z=np.arange(512)/512
    M=basis(z,1,ns).T
    a=beta[:,:16]@M;c=beta[:,16:32]@M
    out=dict(name=name,block=k,n=len(t),start=t[0],end=t[-1],sigma=np.median(abs(err))*1.4826,blocks=g.max()+1)
    for tag,profile,center in [('A1',a,0.),('A2',a,.5),('B1',c,0.),('B2',c,r['second'])]:
        j=np.argmin(profile+(abs(delta(z,center))>.116)*10,axis=1)
        # identical windows for the observed and resampled estimates
        core=np.abs(delta(z,center))<.038
        shoulder=(np.abs(delta(z,center))>.14)&(np.abs(delta(z,center))<.215)
        d=profile[:,shoulder].mean(1)-profile[:,core].mean(1)
        out[tag+'_loss']=d[0];out[tag+'_se']=np.std(d[1:])
        out[tag+'_phase']=z[j[0]];out[tag+'_scatter']=np.std(delta(z[j[1:]],z[j[0]]))
    return out,z,a[0],c[0]
def main():
    values=[];lines=[]
    for _,r in pd.read_csv('secondaries.csv').iterrows():
        for k in ['3I','train','early','middle','late','later1','later2','4V']:
            v=collect(r,k)
            if v is None:continue
            out,z,a,b=v;values.append(out)
            if k in ['train','late']:
                for i in range(0,512,4):lines.append([r['name'],k,z[i],a[i],b[i]])
    pd.DataFrame(values).to_csv('fluxfits.csv',index=False,float_format='%.8g')
    for label in ['train','late']:
        df=pd.DataFrame(lines,columns='name block phase primary secondary'.split())
        df[df.block==label].to_csv('flux_'+label+'.csv',index=False,float_format='%.7g')
    x=pd.DataFrame(values)
    print(x[x.block.isin(['3I','train','late','4V'])&x.name.str.contains('03995|04559|06746|15866')]['name block n A1_loss A2_loss B1_loss B1_se B2_loss B2_se B1_phase B2_phase'.split()].round(4).to_string(index=False))
if __name__=='__main__':main()
