from space import *
from acquire import names
from pathlib import Path
V=Path(os.environ['V'])
B=Path('../accelerations')
bins=192
def prep(p):
    t,A,r,x,y=getfits(p)
    if len(t)<150:return
    w=A[:,r>2.8];w=np.clip(w/np.maximum(.01,medsig(w)),-10,10)
    U=w@np.linalg.eigh(w.T@w)[1][:,-10:][:,::-1]
    g=np.cumsum(np.r_[0,np.diff(t)>.8])
    L=np.array([g==i for i in np.unique(g)]).T
    # slow common terms with periods no shorter than 4.5 days
    W=np.column_stack([L,basis(t-t.min(),1/np.ptp(t),np.arange(1,int(np.ptp(t)/4.5)+1))])
    ap=np.exp(-.5*(r/.74)**2)
    ap=np.array([ap*ap.sum()/(ap@ap),1.*(r<1.5)]).T
    v=remove(orth(np.column_stack([W,U[:,:5]])),A@ap[:,0])
    j=abs(v-np.median(v))<7*max(medsig(v),.01)
    t,A,W,U=t[j],A[j],W[j],U[j]
    if len(t)<120:return
    Z=orth(np.column_stack([W,U[:,:5]]))
    M=-remove(Z,A)
    F=M@ap
    Y=np.column_stack([F,*[-remove(orth(np.column_stack([W,U[:,:k]])),A@ap[:,0])for k in [2,10]]])
    return t,Y,medsig(Y),M,Z,x,y
def run():
    for name in names:
        for f in sorted(V.glob(name+'-s*.fits')):
            out=V/(f.stem+'.npz')
            if out.exists():continue
            try:
                z=prep(f)
                if z is None:print('empty',f.name);continue
                t,Y,s,M,Z,x,y=z
                np.savez(out,t=t,Y=Y,s=s,Z=Z.astype('f4'))
            except Exception as ex:print('bad',f.name,ex,flush=True)
if __name__=='__main__':run()
