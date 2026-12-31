"""Is an OGLE residual signal in TESS? Evaluate sector repeats and map its sky position."""
from second import *
from scipy.optimize import least_squares
def sectors(n):
    for p in sorted(V.glob('G'+n[-6:]+'-s*.npz')):
        d=np.load(p);yield int(p.stem.split('-s')[1]),d
def trial(r):
    # Include strong daily aliases. Do not refit frequency to TESS.
    freqs=abs(r.g4+np.arange(-3,4)*1.002738)
    for j,d in sectors(r.Index):
        t=d['t'];y=d['Y'][:,0].astype(float);s=d['s'][0]
        x=np.column_stack([np.ones(len(t)),harmonics(t,r.f,10)])
        Q=np.linalg.qr(x,mode='reduced')[0]
        res=y-Q@(Q.T@y)
        for i,f in enumerate(freqs):
            if f<.24:continue
            X=harmonics(t,f,1);X-=Q@(Q.T@X)
            C=np.linalg.inv(X.T@X)
            b=C@(X.T@res)
            a=np.linalg.norm(b)
            k=np.unique((t//2).astype(int),return_inverse=True)[1]
            z=C@np.array([np.bincount(k,h*(res-X@b))for h in X.T])
            e=np.sqrt(np.trace(z@z.T)/2)
            yield [r.Index,j,len(t),t.mean(),i-3,f,a,e,a/e,np.angle(b[0]+1j*b[1])/(2*np.pi),np.std(res),s]
def pos(r,a):
    data=[]
    for j,d in sectors(r.Index):
        t=d['t'];F=d['M'].astype(float);w=d['s'][0]
        y=d['Y'][:,0]
        a1=harmonics(t,r.f,10)
        X=np.column_stack([np.ones(len(t)),a1,harmonics(t,a,1)])
        H=np.linalg.pinv(X);v=H@y;B=H@F
        for label,i in [('primary',[2,12]),('other',[21,22])]:
            amp=np.linalg.norm(v[i])
            im=v[i]@B[i]/amp
            data.append((label,j,d['x'],d['y'],im,amp,w/len(t)**.5))
    for k in ['primary','other']:
        sel=[u for u in data if u[0]==k]
        s,x,y,z,A,E=map(np.array,zip(*[u[1:]for u in sel]))
        def fit(j):
            m=j[:,None]&(x*x+y*y<55**2)
            ix=np.where(m)[0]
            def cost(p):
                a,b,c,d,g=p
                return (z[m]-A[ix]*(c*np.exp(-.5*((x[m]-a)**2+(y[m]-b)**2)/g**2)+d))/E[ix]
            return least_squares(cost,[0,0,.34,0,13],bounds=([-38,-38,0,-.5,6],[38,38,4,.5,28])).x
        q=fit(s>0);sig=np.array([fit(s!=j)for j in s]).std(0)*np.sqrt(len(s)-1)
        yield [r.Index,k,a,*q,*sig[:2]]
def run():
    rows=[];allpos=[];marks=[];counts=[]
    for r in pd.read_csv('second.csv',index_col=0).head(20).itertuples():
        for f in sorted(V.glob('G'+r.Index[-6:]+'-s*.summary')):
            counts.append([r.Index,f.stem,*map(float,f.read_text().split(',')),f.with_suffix('.npz').exists()])
        d=pd.DataFrame(trial(r),columns='name sector n t alias g amp err score phase scatter noise'.split())
        if not len(d):continue
        rows.append(d)
        x=d.groupby('alias').agg(med=('score','median'),positive=('score',lambda a:sum(a>3)),mean=('amp','median'),n=('sector','size'))
        j=x.med.idxmax()
        c=d[d.alias==j]
        # Context, not a significance measurement.
        allpos.extend(pos(r,c.g.iloc[0]))
        marks.append([r.Index,r.f,r.g4,j,c.g.iloc[0],len(c),sum(c.score>3),c.score.median(),x.loc[0,'med'] if 0 in x.index else np.nan,np.abs(np.exp(2j*np.pi*c.phase).mean()),c.amp.median(),c.n.sum()])
        print(r.Index,j,len(c),sum(c.score>3),round(c.score.median(),2),flush=True)
    pd.concat(rows).to_csv(V/'alltrial.csv',index=False)
    pd.DataFrame(marks,columns='name f g alias best sectors over3 median original coherence amp n'.split()).to_csv('diskchecks.csv',index=False,float_format='%.8g')
    pd.DataFrame(allpos,columns='name which best east north peak base width jack_e jack_n'.split()).to_csv('diskmap.csv',index=False,float_format='%.7g')
    pd.DataFrame(counts,columns='name id n center field err usable'.split()).to_csv('diskquality.csv',index=False)
if __name__=='__main__':run()
