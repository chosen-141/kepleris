"""Test OGLE-derived waveforms separately on Gaia G windows. Positive coefficients only."""
from neighbours import np,pd,harmonics,curve,cat,W
from scipy.optimize import nnls
def score(t,y,g):
    j=np.unique(t//4,return_inverse=True)[1]
    def solve(k):
        x=g[k];b=nnls(x-x.mean(0),y[k]-y[k].mean())[0]
        return y[k].mean()+(g-x.mean(0))@b,b
    pred,b=solve(j>=0);cv=np.zeros(len(t))
    for k in set(j):cv[j==k]=solve(j!=k)[0][j==k]
    return b,np.mean((y-cv)**2)**.5
def run():
    a=pd.read_csv('origin_near.csv',dtype={'id':str})
    b=pd.read_csv('residual.csv',index_col=0)
    c=pd.read_csv('overlap.csv',index_col=0)
    rows=[]
    for n,d in a.groupby('name'):
        if n not in b.index:continue
        f=1/b.loc[n,'P'];g=b.loc[n,'f']/2
        if n in c.index and c.loc[n,'arcsec']<2:g=1/cat('gd').loc[c.loc[n,'neighbour'],'P']
        t,m,e=curve(n,4)
        X=lambda u:np.column_stack([harmonics(u,f,10),harmonics(u,g,6)])
        A=np.column_stack([np.ones(len(t)),X(t)])
        z=1-10**(-.4*(m-np.median(m)))
        w=1/np.hypot(e,np.median(e))
        beta=np.linalg.lstsq(A*w[:,None],z*w,rcond=None)[0][1:]
        for r in d.itertuples():
            p=W/(r.id+'-epoch')
            if r.sep>2 or not p.exists():continue
            raw=pd.read_csv(p,dtype={'source_id':str})
            assert (raw.source_id==r.id).all()
            u=raw.g_transit_time.values+5197.5-67.184/86400
            y=raw.g_transit_flux.values
            k=np.isfinite(u+y)&(y>0)&~(raw.variability_flag_g_reject.eq(True)|raw.rejected_by_photometry.eq(True)).values
            if sum(k)<15:continue
            u=u[k];y=1-y[k]/np.median(y[k])
            G=X(u)*beta
            x=np.column_stack([G[:,:20].sum(1),G[:,20:].sum(1)])
            co,cv=score(u,y,x)
            rows.append([n,r.id,r.sep,len(u),1/f,1/g,*co,np.std(y),score(u,y,x[:,[0]])[1],score(u,y,x[:,[1]])[1],cv])
    q=pd.DataFrame(rows,columns='name id sep n P otherP main_scale other_scale std main_cv other_cv joint_cv'.split())
    q.to_csv('isolate.csv',index=False,float_format='%.9g')
    print(q.round(5).to_string(index=False))
if __name__=='__main__':run()
