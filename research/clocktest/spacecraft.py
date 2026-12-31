"""TESS-only phase extraction and transfer of fixed OGLE clocks."""
from backwards import X,np,pd,design,template,get,light
from timing import basis
from images import locate
from velocity import orbit
def run():
    table=pd.read_csv('cloud_models.csv')
    raw=pd.read_csv('unbinned.csv')
    rows=[];sums=[]
    for n,folder in [('OGLE-SMC-ECL-03437','s3437'),('OGLE-LMC-ECL-20642','southern')]:
        r=table[(table.name==n)&(table.model=='cycle')].iloc[0]
        t,y,e,w=get(n)
        phase=lambda t:((t-r.E)/r.P)%1
        delay=lambda t:design(t,r['T'])@r[['const','slope','cos','sin']].values.astype(float)
        v=template((phase(t)-delay(t))%1,light(y),w,8)
        for f in sorted((X/folder).glob('G'+n[-5:]+'-s*.npz')):
            a=dict(np.load(f));t=a['t'];Y=a['Y'].astype(float)
            p=phase(t)
            u=np.interp((p-delay(t))%1,np.arange(4097)/4096,v)
            u-=u.mean()
            z=u@a['M'].astype(float)/(u@u)
            east,north,*_=locate(a['x'],a['y'],z)
            A=basis(p,5)
            c=np.linalg.lstsq(A,Y,rcond=None)[0]
            for j in range(4):
                for h in (2,4):
                    q=np.arctan2(c[h+5,j],c[h,j])/(2*np.pi*h)
                    rows.append([n,int(f.stem.split('-s')[1]),j,h,len(t),t.mean(),east,north,q,np.hypot(c[h+5,j],c[h,j])])
    d=pd.DataFrame(rows,columns='name sector aperture harmonic n day east north phase amplitude'.split())
    d.to_csv('space_phase.csv',index=False,float_format='%.10g')
    for (n,j,h),a in d.groupby(['name','aperture','harmonic']):
        a=a.sort_values('day')
        r=table[(table.name==n)&(table.model=='cycle')].iloc[0]
        t=a.day.values
        y=np.unwrap(a.phase.values,period=1/h)*r.P*86400
        L=design(t,0)
        for label in ['binned','circle','eccentric']:
            if label=='binned':u=design(t,r['T'])[:,2:]@np.array([r.cos,r.sin])
            else:
                m=raw[(raw.name==n)&(raw.model==label)&(raw.fold=='full')].iloc[0]
                u=orbit(t,(m['T'],m.e,m.phi))@np.array([m.a,m.b])
            u*=r.P*86400
            def residual(k):
                z=y-k*u
                return z-L@np.linalg.lstsq(L,z,rcond=None)[0]
            slope=np.linalg.lstsq(np.column_stack([L,u]),y,rcond=None)[0][-1]
            yr=np.floor((t-1544.5)/365.25)
            errors=[]
            for sign in (0,1,-1):
                z=y-sign*u;err=[]
                for k in set(yr):
                    b=yr!=k
                    err.append(np.median(abs(z[~b]-L[~b]@np.linalg.lstsq(L[b],z[b],rcond=None)[0])))
                errors.append(np.median(err))
            sums.append([n,j,h,label,len(t),len(set(yr)),slope,*[np.std(residual(k))for k in [0,1]],*errors])
    q=pd.DataFrame(sums,columns='name aperture harmonic model sectors years scale rms_line rms_cycle held_line held_cycle held_reverse'.split())
    q.to_csv('space_compare.csv',index=False,float_format='%.8g')
    print(q[q.aperture==0].round(2).to_string(index=False))
    a=d.query('aperture==0 and harmonic==2')
    print(a.assign(radius=np.hypot(a.east,a.north)).groupby('name').radius.agg(['median','max']))
if __name__=='__main__':run()
