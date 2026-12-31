"""Test the phase, waveform and strength of optical signals on Gaia transits."""
from period_test import design
from data import *
F=1.184425
G=2.126412341
def read(k,band):
    a=pd.read_csv(W/(k+'std0'))
    key='g_transit' if band=='g'else band
    t=a['g_transit_time' if band=='g' else band+'_obs_time'].values
    flux=a[key+'_flux'].values
    err=a[key+'_flux_error'].values
    mask=np.isfinite(t+flux+err)&(flux>0)&(err>0)&(~a['variability_flag_'+band+'_reject'])&(~a.rejected_by_photometry)
    j=mask.values
    med=np.median(flux[j])
    return 5197.5+t[j]-88/86400,1-flux[j]/med,err[j]/med
def templates():
    ts=[];bs=[]
    for era,t,y,s in ogle('1749'):
        # primary has a weak phase drift. Interpolate its two fitted OGLE shapes.
        X=np.column_stack([np.ones(len(t)),design(t,F,8),design(t,G/2,4)])
        w=1/np.hypot(s,.004)
        for _ in range(3):
            b=np.linalg.lstsq(X*w[:,None],y*w,rcond=None)[0]
            w=np.sqrt(np.minimum(1,.017/np.maximum(abs(y-X@b),1e-10)))/np.hypot(s,.004)
        ts.append(t.mean());bs.append(b)
    pd.DataFrame(dict(term=np.arange(len(b)),I3=bs[0],I4=bs[1])).to_csv('ogle_shape.csv',index=False,float_format='%.11g')
    def predict(t):
        h=(t-ts[0])/(ts[1]-ts[0])
        p=design(t,F,8)
        y1=(p@bs[0][1:17])*(1-h)+(p@bs[1][1:17])*h
        b=(bs[0][-8:]+bs[1][-8:])/2
        y2=design(t,G/2,4)
        high=y2[:,[1,5]]@b[[1,5]]
        low=y2[:,[0,4]]@b[[0,4]]
        return y1,high,low
    return predict
def calc(t,y,cols):
    X=np.column_stack([np.ones(len(y)),*cols])
    B=np.linalg.pinv(X);beta=B@y;fit=X@beta
    d=y-fit;grp=np.unique(np.floor(t/4),return_inverse=True)[1]
    zz=np.column_stack([np.bincount(grp,d*v) for v in B])
    se=np.linalg.norm(zz,axis=0)
    err=[]
    for k in np.unique(grp):
        j=grp==k
        err.extend(y[j]-X[j]@np.linalg.lstsq(X[~j],y[~j],rcond=None)[0])
    return [len(t),max(grp)+1,np.std(y),np.std(d),np.mean(np.square(err))**.5,beta[-1],se[-1],beta[-1]/max(1.e-12,se[-1])]
def run():
    predict=templates();rows=[];by_epoch=[];scan=[]
    for band in ['g','bp','rp']:
        t,y,e=read('1749',band)
        p,a,b=predict(t)
        for name,cols in [('primary',[p]),('single_scale',[p+a+b]),('plus_high',[p,a]),('plus_both',[p,a+b]),('split',[p,a,b]),('flex',[p,design(t,F,2),a])]:
            rows.append(['1749',band,name,*calc(t,y,cols)])
        for ti,yi,ei,pi,ai,bi in zip(t,y,e,p,a,b):by_epoch.append(['1749',band,ti,yi,ei,pi,ai,bi])
        # phase scan with fixed high-frequency prediction, after allowing primary shape error
        X=np.column_stack([np.ones(len(y)),p,design(t,F,2)])
        Q=np.linalg.qr(X)[0]
        d=y-Q@(Q.T@y)
        # use known delay directly for targeted projection and offsets
        phi=np.linspace(0,1,720,endpoint=False)
        J=design(t,G,1);v=np.linalg.lstsq(J,a,rcond=None)[0];z=np.angle(v[0]+1j*v[1])
        X=np.cos(2*np.pi*((t[:,None]-8000)*G-phi)-z)
        X-=Q@(Q.T@X)
        r=d@X/np.linalg.norm(d)/np.linalg.norm(X,axis=0)
        scan.append([band,r[0],r.max(),((phi[r.argmax()]+.5)%1-.5)])
    df=pd.DataFrame(rows,columns='tag band model n blocks raw_rms rms cv_rms scale se score'.split())
    df.to_csv('gaia_fit.csv',index=False,float_format='%.9g')
    pd.DataFrame(by_epoch,columns='tag band time loss error orbital strong weak'.split()).to_csv('gaia_prediction.csv',index=False,float_format='%.10g')
    pd.DataFrame(scan,columns=['band','corr','max','offset']).to_csv('phase.csv',index=False,float_format='%.8g')
    print(df.round(4).to_string(index=False),scan,flush=True)
if __name__=='__main__':run()
