"""Seasonal timing models and direct tests in each half of the orbit."""
from seasons import prep,harmonics,np,pd,minimize_scalar
from glob import glob
D=pd.concat([pd.read_csv(p) for p in sorted(glob('season_*.csv'))],ignore_index=True)
def design(t,period,degree):
    x=(t-6000)/365.25
    Z=np.vander(x,degree+1,increasing=True)
    if period:Z=np.column_stack([Z,np.cos(2*np.pi*x/period),np.sin(2*np.pi*x/period)])
    return Z
def train(b,degree=1,sine=True):
    t=b.day.values;y=np.unwrap(b.delay.values,period=.5)
    w=1/(b.error.values**2+.002**2)
    def fit(p):
        X=design(t,p,degree);B=X.T*w
        z=np.linalg.solve(B@X,B@y)
        return np.average((y-X@z)**2,weights=w),z
    p=0
    if sine:
        grid=1/np.linspace(1/25,1/2.2,270)
        j=np.argmin([fit(g)[0] for g in grid])
        p=minimize_scalar(lambda x:fit(x)[0],bounds=(grid[min(j+1,269)],grid[max(0,j-1)]),method='bounded').x
    score,z=fit(p)
    return (p,np.linalg.norm(z[-2:]) if sine else 0.,score**.5),lambda u:design(u,p,degree)@z
def shift(t,y,e,r,pred):
    p=((t-r.E)/r.P)%1;w=1/(e**2+np.median(e)**2)
    def basis(p):return np.column_stack([np.ones(len(p)),harmonics(p,1,6)])
    def solve(X,y,w):
        B=X.T*w
        return np.linalg.solve(B@X+np.eye(X.shape[1])*1.e-6,B@y)
    def rms(x):return np.sqrt(np.average((x-y)**2,weights=w))
    def score(p):
        X=basis(p)
        return rms(X@solve(X,y,w))
    # Use no time-varying correction to construct the stationary template for each era.
    X=basis(p);coef=solve(X,y,w)
    out=[]
    for j in np.unique(np.floor((t-50)/365.25)):
        mask=np.floor((t-50)/365.25)==j
        for k in [0,1]:
            a=mask&(np.cos(2*np.pi*p)*(-1)**k>=0)
            if sum(a)<14:continue
            def loss(b):
                m=basis(p[a]-b)@coef
                z=np.column_stack([np.ones(len(m)),m])
                c=solve(z,y[a],w[a])
                return np.sum((z@c-y[a])**2*w[a])
            best=minimize_scalar(loss,bounds=(-.12,.12),method='bounded').x
            out.append([k,t[a].mean(),a.sum(),best,pred(t[a]).mean()])
    return score(p),score(p-pred(t)),out
def run():
    scores=[];rows=[];bands=[];halves=[]
    names=pd.read_csv('blg3_top.csv',index_col=0)
    for n in pd.read_csv('waves.csv').name:
        a=D[(D.name==n)&D.era.isin(['3I','4I'])&(D.error<.02)].sort_values('day')
        for key,b,d in [('last5',a.iloc[:-5],a.iloc[-5:]),('old',a,D[(D.name==n)&(D.era=='2I')&(D.error<.02)])]:
            if not len(d):continue
            scores0=[];y=d.delay.values
            for i,s in [(1,False),(2,False),(1,True)]:
                info,pred=train(b,i,s)
                scores0.append(np.mean((((pred(d.day.values)-y+.25)%.5)-.25)**2)**.5)
            scores.append([n,key,len(b),len(d),*info,*scores0])
        if n[-6:] not in ('194940','280041','297904','300201','350456','306321'):continue
        info,pred=train(a)
        for era in ['2I','3I','4I','4V']:
            data=prep(n,era)
            if data is None:continue
            rms0,rms1,out=shift(*data,names.loc[n],pred)
            bands.append([n,era,len(data[0]),rms0,rms1])
            for v in out:rows.append([n,era,*v])
    pd.DataFrame(scores,columns='name test train n period amplitude scatter linear quad sine'.split()).to_csv('checks.csv',index=False,float_format='%.8g')
    pd.DataFrame(bands,columns='name era n raw shifted'.split()).to_csv('profiles.csv',index=False,float_format='%.8g')
    h=pd.DataFrame(rows,columns='name era half day n delay prediction'.split())
    h.to_csv('halves.csv',index=False,float_format='%.9g')
    for (n,k),d in h[h.era.isin(['3I','4I'])].groupby(['name','half']):
        if len(d)<8:continue
        v=d.prediction.values;u=d.delay.values
        X=design(d.day.values,0,1)
        u=u-X@np.linalg.lstsq(X,u,rcond=None)[0];v=v-X@np.linalg.lstsq(X,v,rcond=None)[0]
        halves.append([n,k,len(d),np.corrcoef(u,v)[0,1],u@v/(v@v)])
    pd.DataFrame(halves,columns='name half n correlation scale'.split()).to_csv('independent.csv',index=False,float_format='%.8g')
if __name__=='__main__':run()
