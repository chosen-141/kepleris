"""Localize separate eclipses in public TESS cutouts and make two student examples."""
from backwards import get,catalog,pd,np,X,design,template,light
from scipy.optimize import least_squares
from figures import panels,save,navy,green,rust
def locate(x,y,z):
    # Equal-pixel loss. Allow asymmetric blur, no prior on proximity within the box.
    x=x/21;y=y/21
    peak=z.argmax()
    def residual(p):
        a,b,s,h,w,m,c=p
        u=(x-a)/s;v=(y-b)/h
        return m*np.exp(-.5*(u*u+v*v+2*w*u*v))+c-z
    start=[x[peak],y[peak],.7,.7,0,max(z.max(),.001),0.]
    fit=least_squares(residual,start,bounds=([-10,-10,.32,.32,-.6,0,-np.inf],[10,10,1.8,1.8,.6,np.inf,np.inf]))
    a,b,s,h,w,m,c=fit.x
    return a*21,b*21,s,h,m,np.std(fit.fun),np.hypot(x[peak],y[peak])*21
def run():
    folds=[]
    rows=[]
    for h in pd.read_csv('cloud_models.csv').query("model=='cycle'").itertuples():
        n=h.name
        if not n.endswith(('20642','05057','02828')):continue
        t,m,e,w=get(n)
        def phase(t):
            return ((t-h.E)/h.P-design(t,h.T)@np.array([h.const,h.slope,h.cos,h.sin]))%1.
        v=template(phase(t),light(m),w,8)
        for f in sorted((X/'southern').glob('G'+n[-5:]+'-s*.npz')):
            a=dict(np.load(f));x,y=a['x'],a['y']
            k=int(f.stem.split('-s')[1])
            p=phase(a['t'])
            u=np.interp(p,np.arange(4097)/4096,v)
            for j in [-1,0,1]:
                mask=np.ones(len(p),bool)if j<0 else np.cos(p*2*np.pi)*(-1)**j>=0
                q=u[mask]-u[mask].mean()
                z=q@a['M'][mask].astype(float)/(q@q)
                rows.append([n,k,j,mask.sum(),*locate(x,y,z)])
            if n.endswith('20642') and k in (11,35):
                folds.append((k,p,a['Y'][:,0].astype(float)))
    d=pd.DataFrame(rows,columns='name sector half n east north width1 width2 amplitude scatter peak'.split())
    d.to_csv('centers.csv',index=False,float_format='%.8g')
    d['r']=np.hypot(d.east,d.north)
    print(d.groupby(['name','half'])[['r','east','north','peak']].median())
    print(d.groupby(['name','half']).r.agg(['size','max',lambda s:(s<10).sum()]))
    a,b=panels()
    for ax,(k,p,u),title in zip([a,b],sorted(folds,reverse=True),['A','B']):
        # Align each example using the same catalogue linear clock.
        r=pd.read_csv('cloud_models.csv').query("model=='line' and name=='OGLE-LMC-ECL-20642'").iloc[0]
        t=np.load(X/'southern'/('G20642-s'+str(k)+'.npz'))['t']
        p=(((t-r.E)/r.P-design(t,0)@np.array([r.const,r.slope]))+.25)%1-.25
        y=-(u-u.mean())/u.std()
        edges=np.linspace(-.25,.75,51)
        g=pd.DataFrame(dict(p=p,y=y)).groupby(np.digitize(p,edges)).median()
        ax.scatter(g.p,g.y,s=12,color=green)
        ax.axvline(0,color=rust,lw=.85,ls='--')
        ax.axvline(.5,color=rust,lw=.85,ls='--')
        ax.set(xlabel='Phase on the steady clock',ylabel='Relative brightness (standardized)',title='Example '+title,xlim=(-.25,.75))
    save('practice')
if __name__=='__main__':run()
