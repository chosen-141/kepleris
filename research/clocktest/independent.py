"""Transfer an OGLE flux template to Gaia and TESS. Diagnostic shifts and pixel centroids."""
from timing import np,pd,X,read,template,wave
from scipy.optimize import minimize_scalar
from stars import curve
from pathlib import Path
def light(m):
    return 1-10**(-.4*(m-np.median(m)))
def setup(n,clock):
    if n.endswith('200302'):
        r=pd.read_csv(X/'solutions.csv',index_col=0).loc[n]
        P,E=r.P,r.E
        fn=lambda t:wave(t,r)/(P*86400) if clock=='published' else 0*t
    else:
        r=pd.read_csv('../extend/blg3_top.csv',index_col=0).loc[n]
        P,E=r.P,r.E
        i=0 if n.endswith('194940') else 1
        g=pd.read_csv(f'../extend/forecast{i}.csv').query('degree==1 and eccentric')
        fn=lambda t:np.interp(t,g.day,g.delay) if clock=='published' else 0*t
    t,m,e=read(n)
    k=(abs(m-np.median(m))<1.5)&(e<3*np.median(e)+.008)
    t,m,e=t[k],m[k],e[k]
    w=1/(1+(e/np.median(e))**2)
    v=template(((t-E)/P-fn(t))%1,light(m),w,10)
    def pred(u,h=0):
        return np.interp(((u-E)/P-fn(u)-h)%1,np.arange(4097)/4096,v)
    return P,E,pred
def measure(t,y,pred,window):
    blocks=np.unique(t//window,return_inverse=True)[1]
    Y=y-y.mean()
    def fit(h):
        x=pred(t,h)
        x=x-x.mean();amp=max(0,x@Y/(x@x))
        return amp,Y-amp*x,x
    def loss(h):return np.std(fit(h)[1])
    grid=np.linspace(-.12,.12,25);h=grid[np.argmin([loss(x)for x in grid])]
    h=minimize_scalar(loss,bounds=(h-.011,h+.011),method='bounded').x
    amp,r,x=fit(h)
    dev=amp*(pred(t,h+.0001)-pred(t,h-.0001))/.0002
    A=np.column_stack([x*0+1,x,dev]);L=np.linalg.pinv(A)
    err=np.array([np.linalg.norm(np.bincount(blocks,k*r)) for k in L])
    raw=pred(t)
    vals=np.column_stack([np.ones(len(t)),raw])
    # Delete one time group at a time to calibrate the unshifted template.
    f=np.zeros(len(t));b=f.copy()
    for i in set(blocks):
        a=blocks!=i
        if not a.any():continue
        x0=raw[a]-raw[a].mean()
        b[~a]=y[a].mean()
        f[~a]=b[~a]+max(0.,x0@y[a]/max(1.e-12,x0@x0))*(raw[~a]-raw[a].mean())
    rms=lambda z:np.sqrt(np.mean(z*z))
    return [len(t),len(set(blocks)),t.mean(),np.corrcoef(raw,y)[0,1],rms(y-b),rms(y-f),h,err[2],amp,err[1],np.std(r)],pred(t,h)
def run():
    rows=[];locations=[]
    near=pd.read_csv('near.csv',dtype={'id':str})
    for n in pd.read_csv('targets.csv').name:
        batches=[]
        for r in near[near.name==n].itertuples():
            p=X/(r.id+'-epoch')
            if not p.exists() or r.sep>.7:continue
            a=pd.read_csv(p,dtype={'source_id':str})
            assert (a.source_id==r.id).all()
            for key in ['g','bp','rp']:
                y=a['g_transit_flux' if key=='g' else key+'_flux'].values
                u=a['g_transit_time' if key=='g' else key+'_obs_time'].values+5197.5-67.184/86400
                ok=np.isfinite(y+u)&(y>0)&~(a['variability_flag_'+key+'_reject'].eq(True)|a.rejected_by_photometry.eq(True)).values
                if sum(ok)>=12:batches.append((key,0,u[ok],1-y[ok]/np.median(y[ok]),4,None))
        for path in sorted((X/'space').glob('G'+n[-6:]+'-s*.npz')):
            a=dict(np.load(path))
            for ap in range(4):batches.append((path.stem.split('-')[1],ap,a['t'],a['Y'][:,ap],2,a))
        for clock in ['catalogue','published']:
            P,E,pred=setup(n,clock)
            for band,ap,t,y,g,data in batches:
                info,x=measure(t,y,pred,g)
                rows.append([n,band,ap,clock,*info,info[6]*P*86400,info[7]*P*86400])
                if data is not None and ap==0 and clock=='published':
                    q=x-x.mean();c=q@data['M']/(q@q)
                    # Simple positive core centroid in a fixed two-pixel radius.
                    dx=data['x'].ravel();dy=data['y'].ravel()
                    wt=np.maximum(0,c)*(np.hypot(dx,dy)<42)
                    if wt.sum()>0:
                        locations.append([n,band,np.average(dx,weights=wt),np.average(dy,weights=wt),np.hypot(dx,dy)[c.argmax()]])
    d=pd.DataFrame(rows,columns='name band aperture clock n blocks day corr cv_flat cv_model phase ephase amplitude eamp free_rms seconds se'.split())
    d.to_csv('space.csv',index=False,float_format='%.9g')
    pd.DataFrame(locations,columns='name band dx dy peak_sep'.split()).to_csv('locations.csv',index=False,float_format='%.7g')
    a=d[d.aperture==0]
    print(a[a.clock=='published'][['name','band','n','day','corr','cv_flat','cv_model','seconds','se']].round(4).to_string(index=False))
if __name__=='__main__':run()
