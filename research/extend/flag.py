"""Check split peaks after fitting the catalogue waveform at higher order."""
from driftsearch import W,cat,extra,pd,np
from stars import curve
from second import harmonics
from scipy.optimize import minimize_scalar
def fit(t,m,e,P,g,k,drift=False):
    x=harmonics(t,1/P,k)
    if drift:x=np.column_stack([x,(t[:,None]-t.mean())/np.ptp(t)*x[:,:min(k,6)]])
    z=np.column_stack([np.ones(len(t)),x,harmonics(t-8000,g,1)])
    y=m-np.median(m);w0=1./(1+(e/np.median(e))**2);w=w0
    for j in range(3):
        b=z.T*w
        M=np.linalg.solve(b@z+np.eye(z.shape[1])*.08,b)
        beta=M@y
        res=y-z@beta
        w=w0*np.minimum(1.,4*np.median(abs(res))/(abs(res)+1.e-10))
    ids=np.unique(t//5,return_inverse=True)[1]
    amp=np.linalg.norm(beta[-2:]);err=np.linalg.norm(np.bincount(ids,(beta[-2:]@M[-2:]/amp)*res))
    phase=np.angle(beta[-2]+1j*beta[-1])/(2*np.pi)
    return amp,err,phase
def run():
    a=pd.read_csv(W/'peaks.csv').sort_values('score',ascending=False)
    stats=pd.DataFrame([list(map(int,(W/'total').read_text().split()))+[a.name.nunique()]],columns='attempted searched input_rows kept peaks unique_hits'.split())
    stats.to_csv('residual_log.csv',index=False)
    a=a.drop_duplicates('name').set_index('name').join(cat('gd')).join(extra('gd',set(a.name)))
    out=[]
    for n,r in a.iterrows():
        t,m,s=curve(n,4);k=(s<3*np.median(s)+.01)&(abs(m-r.I)<1.2)
        t,m,s=t[k],m[k],s[k]
        if len(t)<250:continue
        d=np.ptp(t)
        # Refine in I only by following the measured inter-window phase difference.
        f=r.freq+r.lag/(t[t>=r.split].mean()-t[t<r.split].mean())
        x=[]
        for k in [8,16]:
            amp,se,p=fit(t,m,s,r.P,f,k,True)
            x.extend([amp,se,p,amp/max(se,1.e-12)])
        if sum(t<r.split)>100 and sum(t>=r.split)>80:
            for h in [t<r.split,t>=r.split]:
                amp,se,p=fit(t[h],m[h],s[h],r.P,f,12)
                x.extend([amp,se,p,amp/max(se,1.e-12)])
        else:continue
        u,y,h=curve(n,4,'V')
        if len(y)>=35:
            amp,se,p=fit(u,y,h,r.P,f,min(8,len(y)//12))
            x.extend([amp,se,p,amp*np.cos(2*np.pi*(p-x[6]))/max(se,1.e-12)])
        else:x.extend([np.nan]*4)
        out.append([n,f,len(y),*x])
    q=pd.DataFrame(out,columns=['name','f','nv']+[p+b for b in ['8','16','early','late','V']for p in ['amp','err','phi','sn']]).set_index('name').join(a)
    q['coherence']=np.cos(2*np.pi*(q.phiearly-q.philate))
    q['rank']=np.minimum(q.sn8,q.sn16)*np.maximum(0,q.coherence)
    q.sort_values('rank',ascending=False,inplace=True)
    q.to_csv(W/'verified.csv',float_format='%.10g')
    q.head(150).to_csv('residual.csv',float_format='%.10g')
    print(stats.to_string(),q[['I','P','f','amp16','sn16','snearly','snlate','snV','rank','remark']].head(18).round(4).to_string())
if __name__=='__main__':run()
