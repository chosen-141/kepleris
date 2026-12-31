"""Transfer circular, linear and quadratic OGLE clocks to TESS without phase adjustment."""
from backwards import *
from independent import measure as phase_fit
def run(output='cloud_tess.csv',folder='southern'):
    a=pd.read_csv('cloud_models.csv')
    rows=[]
    for n in targets():
        files=sorted((X/folder).glob('G'+n[-5:]+'-s*.npz'))
        if output=='cloud_tess.csv':
            keep=set(pd.read_csv('initial_south.csv').file)
            files=[f for f in files if f.with_suffix('.fits').name in keep]
        if not files:continue
        t,m,e,w=get(n)
        r=catalog().loc[n]
        z=a[a.name==n]
        h=z[z.model=='cycle'].iloc[0]
        c=h[['const','slope','cos','sin']].values.astype(float)
        T=h['T']
        v=template(((t-r.E)/r.P-design(t,T)@c)%1,light(m),w,8)
        for f in files:
            M=dict(np.load(f));t=M['t'];Y=M['Y'].astype(float)
            Y-=Y.mean(0)
            p=((t-r.E)/r.P)%1
            fn=lambda s:np.interp(s%1,np.arange(4097)/4096,v)
            scores=[]
            for row in z.itertuples():
                B=design(t,row.T);beta=np.array([row.const,row.slope,row.cos,row.sin])[:B.shape[1]]
                u=fn(p-B@beta)
                u-=u.mean()
                scores.append(u@Y/np.linalg.norm(u)/np.linalg.norm(Y,axis=0))
            wgt=u@M['M']/(u@u)
            radius=np.hypot(M['x'].ravel(),M['y'].ravel())
            peak=radius[np.argmax(wgt)]
            mod=p-design(t,T)@c
            var=design(t,T)@c-design(t,0)@z[z.model=='line'][['const','slope']].values[0]
            def func(t,shift=0):return fn(mod-shift)
            for j in range(4):
                q,_=phase_fit(t,Y[:,j],func,2.)
                rows.append([n,int(f.stem.split('-s')[1]),j,len(t),t.mean(),peak,*[x[j]for x in scores],var.mean(),q[6],q[7],q[8],q[9]])
    a=pd.DataFrame(rows,columns='name sector aperture n day peak line quad cycle predicted offset se depth error'.split())
    a.to_csv(output,index=False,float_format='%.9g')
    for (n,j),g in a.groupby(['name','aperture']):
        print(n,j,len(g),sum(g.cycle>g.line),sum(g.cycle>g.quad),round(g.cycle.median(),3),sum(g.peak<22),round(abs(g.offset).median(),4))
if __name__=='__main__':run()
