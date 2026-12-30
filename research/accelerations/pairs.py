"""Can non-sinusoidal structure and alternating minima be predicted outside the search data?"""
from shape import *
from secondary import delta
from scipy.optimize import minimize_scalar
def dataset(name,sample,f):
    R=catalog().loc[name]
    t,y,s=series(name,'4I' if sample in ('train','late')else sample)
    if sample in ('train','late'):
        q=t<9000 if sample=='train' else t>=9000
        t,y,s=t[q],y[q],s[q]
    if len(t)<80:return None
    w=weights(t,s);y-=np.median(y)
    nh=min(14,max(4,len(t)//30))
    N=basis((t-R.E)/R.P,1,np.arange(1,nh+1))
    g=np.floor(t/365.25).astype(int)
    N=np.column_stack((N,g[:,None]==np.unique(g)))
    # Calculate fixed robust weights based on a joint training-frequency model.
    H=np.column_stack((N,basis(t-7300,f/2,np.arange(1,13))))
    Z=H.T*w
    r=y-H@np.linalg.solve(Z@H+np.eye(H.shape[1])*1e-6,Z@y)
    w=w*np.minimum(1,4*max(.004,1.48*np.median(abs(r)))/np.maximum(abs(r),1e-6))
    return t,y,w,N
def elim(d,f,skip=()):
    t,y,w,N=d
    X=basis(t-7300,f/2,np.arange(1,13))
    if len(skip):N=np.column_stack((N,X[:,skip]))
    Z=N.T*w
    J=np.column_stack((X,y))
    H=J-N@np.linalg.solve(Z@N+np.eye(N.shape[1])*1.e-6,Z@J)
    return H[:,:-1],H[:,-1]
def fit(d,f):
    t,y,w,N=d
    X,r=elim(d,f)
    Z=X.T*w
    b=np.linalg.solve(Z@X+np.eye(24)*.02,Z@r)
    return b,np.sum(w*(r-X@b)**2)
def score(d,f,b,skip):
    if d is None:return [np.nan]*4
    t,y,w,N=d
    X,r=elim(d,f,skip)
    u=X@b;g=np.unique(np.floor(t/15),return_inverse=True)[1]
    den=w@(u**2)
    b0=(w*u)@r/den
    err=np.linalg.norm(np.bincount(g,w*u*(r-u*b0)))/den
    s=np.bincount(g,w*u*r)
    return [b0,b0/max(1.e-12,err),s.sum()/np.linalg.norm(s),float(np.min(s.sum()-s)/den)]
def search():
    a=pd.read_csv('../magellanic/additional.csv').set_index('name')
    cross=pd.read_csv('cross.csv').set_index('name')
    even=np.arange(1,24,2)
    rows=[]
    notes={}
    for cloud in ['smc','lmc']:
        for line in (C/(cloud+'_3_remarks.txt')).read_text().splitlines():
            if line.startswith('OGLE-'):notes[line.split()[0]]=line.split(' ',1)[1].strip()
    for name,r in a.iterrows():
        tr=dataset(name,'train',r.f)
        result=minimize_scalar(lambda u:fit(tr,r.f+u)[1],bounds=(-.000075,.000075),method='bounded',options={'xatol':3.e-10})
        f=r.f+result.x
        b,err=fit(tr,f)
        z=np.arange(1024)/1024;m=basis(z,1,np.arange(1,13))@b
        i=np.argmax(m);j=np.argmax(m-(abs(delta(z,z[i]))<.31)*np.ptp(m)*2)
        min1=m[i]-np.percentile(m,10);min2=m[j]-np.percentile(m,10)
        h=np.roll(m,512)
        v=dict(name=name,primary=r.P,trial=2/f,f=f,depth1=min1,depth2=min2,sep=(z[j]-z[i])%1,
            alt=np.std(m-h)/np.ptp(m),contrast=(m.max()+m.min())/np.ptp(m),base=np.percentile(m,10),
            text=bool(cross.loc[name,'Zasche_text']),old_note=notes.get(r.old,''))
        for samp in ['late','3I','4V']:
            d=dataset(name,samp,f)
            for part,k in [('wave',[]),('extra',[1,13]),('odd',even)]:
                for lab,res in zip(['scale','sn','blocks','worst'],score(d,f,b,k)):
                    v[samp+part+'_'+lab]=res
        rows.append(v)
    a=pd.DataFrame(rows)
    a.to_csv('waveforms.csv',index=False,float_format='%.8g')
    z=a[(a.lateextra_sn>3)&(a.latewave_sn>5)&(a.lateextra_worst>0)]
    print(len(z),sum(z.text));print(z.nlargest(16,'lateextra_sn')['name primary trial depth1 depth2 sep contrast latewave_sn lateextra_sn lateodd_sn 3Iextra_sn 4Vextra_sn text'.split()].round(3).to_string(index=False))
if __name__=='__main__':search()
