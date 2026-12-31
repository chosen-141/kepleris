"""Transfer the Gaia G frequency and primary profile to two independent surveys."""
from data import *
def design(t,f,N):
    phase=2*np.pi*(t[:,None]-8000)*f*np.arange(1,N+1)
    return np.column_stack([np.cos(phase),np.sin(phase)])
def model(t,r):
    # Gaia epochs are in TCB days after 2455197.5. Approximate heliocentric UTC.
    phase=((t-5197.5+88/86400-r.reference_time)*r.frequency)%1
    d=(phase-r.geom_model_gaussian1_phase+.5)%1-.5
    return np.exp(-.5*(d/r.geom_model_gaussian1_sigma)**2)
def assess(key,t,y,r,part):
    p=1.8191424
    # remove the two eclipse signals of the canonical binary using local harmonics
    X=np.column_stack([np.ones(len(y)),design(t,1/p,12)])
    Q=np.linalg.qr(X,mode='reduced')[0]
    def proj(x):return x-Q@(Q.T@x)
    a=proj(y)
    e=model(t,r)
    g=proj(e)
    f=proj(design(t,r.frequency,4))
    b=np.linalg.lstsq(f,a,rcond=None)[0]
    loss=g@a/(g@g)
    k=np.unique(np.floor(t/2),return_inverse=True)[1]
    se=np.linalg.norm(np.bincount(k,g*(a-g*loss)/(g@g)))
    # Offsets in trial phase to control for sparse and uneven sampling
    c=np.arange(0,1,.005)
    def shift(s):
        v=proj(model(t-s/r.frequency,r))
        return v@a/(v@v)
    h=np.array([shift(s)for s in c])
    return [key,part,len(t),t.mean(),np.std(y),np.std(a),np.std(a-f@b),loss,se,loss/se,loss/np.std(y),h.max(),c[h.argmax()],np.mean(h>=h[0])]
def run():
    r=pd.read_csv(W/'5881eb').iloc[0]
    rows=[]
    for j,t,y,s in ogle('5881'):
        if j==3:rows.append(assess('OGLE-III',t,y,r,'I'))
    for p in sorted((V/'validation').glob('G005881-s*.npz')):
        with np.load(p) as z:
            for j in [0,1,2,3]:rows.append(assess(p.stem.split('-')[-1],z['t'],z['Y'][:,j].astype(float),r,str(j)))
    q=pd.DataFrame(rows,columns='epoch reduction count time raw_rms residual_rms additional_rms depth se score depth_over_rms max_depth offset_rank fraction_as_large'.split())
    q.to_csv('transfer.csv',index=False,float_format='%.9g')
    print(q[q.reduction.isin(['I','0'])].round(5).to_string(index=False))
if __name__=='__main__':run()
