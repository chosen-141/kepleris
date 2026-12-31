"""Forecast tests on later OGLE data and fresh TESS imagery."""
from curvature import fit,prep,np,pd,W
from scipy.stats import binomtest
from pathlib import Path
from second import harmonics
def shape(p,k=6):
    return np.column_stack([np.ones(len(p)),harmonics(p,1,k)])
def prediction(r,data,linear):
    t,m,s=data
    info,(x,p,model,err,_,w)=fit(*data,r.P,r.E,[r.linear,0.] if linear else [r.linear,r.quad],fixed=linear)
    def phase(t):
        x=(t-info['time'])/info['scale']
        return ((t-r.E)/r.P-info['a']*x-info['b']*x*x)%1
    X=shape(phase(t))
    coef=np.linalg.lstsq(X*np.sqrt(w[:,None]),np.sqrt(w)*m,rcond=None)[0]
    return lambda u:shape(phase(u))@coef
def early():
    rows=[]
    for n,r in pd.read_csv('early_sample.csv',index_col=0).iterrows():
        from stars import curve
        t,m,s=curve(n,4)
        a=t<9400
        late=(t>=9400)&(s<3*np.median(s[a])+.01)
        if late.sum()<40:continue
        data=t[a],m[a],s[a]
        lin,quad=[prediction(r,data,meth)(t[late]) for meth in [True,False]]
        obs=m[late]
        # Early data fix the magnitude scale and phase. Use median absolute deviations about zero.
        q=[n,r.P,r.I,a.sum(),late.sum(),min(t[late]),max(t[late]),r.score]
        for f in [lin,quad,.5*(lin+quad)]:
            q.extend([np.median(abs(obs-f)),np.sqrt(np.mean((obs-f)**2))])
        rows.append(q)
    d=pd.DataFrame(rows,columns='name P I ntrain ntest start stop score linear rms_linear quadratic rms_quadratic mix rms_mix'.split())
    d.to_csv('early_errors.csv',index=False,float_format='%.9g')
    for label in ['quadratic','mix','rms_quadratic','rms_mix']:
        x=d[label];y=d['rms_linear'if label.startswith('rms')else 'linear']
        print(label,len(x),sum(x<y),x.median(),y.median(),binomtest(sum(x<y),len(x)).pvalue,flush=True)
def measure(p,y,w,t):
    X=shape(p,4)
    B=X.T*w
    D=np.linalg.pinv(B@X)@B
    beta=D@y
    err=y-X@beta
    idx=np.unique(t//2,return_inverse=True)[1]
    v=beta[[2,6]]
    A=np.linalg.norm(v)
    j=D[[2,6]]
    C=np.array([np.bincount(idx,row*err) for row in j])
    se=np.linalg.norm(v@C)/max(A,1.e-20)
    return np.angle(v[0]+1j*v[1])/(4*np.pi),A,se,idx.max()+1
def sky():
    where=W/'sky'
    a=pd.read_csv('gd4_top.csv',index_col=0).query('I<16').head(20)
    rows=[];manifest=[]
    import json
    for n,r in a.iterrows():
        prefix='G'+n[-6:]
        query=where/(prefix+'-sectors')
        if not query.exists():
            manifest.append([n,'','unavailable',0]);continue
        sec=sorted(set(int(u['sector'])for u in json.loads(query.read_text())['results']))
        if not sec:manifest.append([n,'','no sectors',0]);continue
        points=[]
        for i in sec:
            p=where/(prefix+f'-s{i}.npz')
            if not p.exists():
                manifest.append([n,i,'quality' if p.with_suffix('.summary').exists()else 'unavailable',0]);continue
            points.append(p)
        if not points:continue
        data=prep(n,'4I')
        t,y,e=data
        tests=[]
        for fixed in [False,True]:
            x,_=fit(*data,r.P,r.E,[r.linear,0.] if fixed else [r.linear,r.quad],fixed=fixed)
            def correction(t,x=x):
                h=(t-x['time'])/x['scale']
                return x['a']*h+x['b']*h*h
            zero=measure(((t-r.E)/r.P-correction(t))%1,y,1/(e**2+np.median(e)**2),t)[0]
            tests.append((zero,correction))
        for f in points:
            d=np.load(f);u=d['t'];s=int(f.stem.split('-s')[1])
            manifest.append([n,s,'reduced',len(u)])
            for ap in range(4):
                h,A,se,blocks=measure(((u-r.E)/r.P)%1,d['Y'][:,ap],np.ones(len(u)),u)
                b=[abs((h-zero-shift(u.mean())+.25)%.5-.25) for zero,shift in tests]
                rows.append([n,s,ap,len(u),u.mean(),max(t),u.mean()>max(10620,max(t)),A,se,blocks,len(u)>=300 and A>5*se and blocks>=5,h,*b])
    pd.DataFrame(manifest,columns='name sector status count'.split()).to_csv('sky_inventory.csv',index=False)
    b=pd.DataFrame(rows,columns='name sector aperture n day last late amp err blocks good phase quad_error linear_error'.split())
    b.to_csv('sky_time.csv',index=False,float_format='%.10g')
    for ap in range(4):
        d=b[(b.aperture==ap)&(b.late==True)&(b.good==True)].sort_values('day').drop_duplicates('name',keep='last')
        wins=sum(d.quad_error<d.linear_error)
        if len(d):print('aperture',ap,len(d),wins,d.quad_error.median(),d.linear_error.median(),binomtest(wins,len(d)).pvalue)
if __name__=='__main__':
    import sys
    if 'early' in sys.argv:early()
    if 'sky' in sys.argv:sky()
