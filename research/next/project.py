"""Evaluate out-of-instrument predictions. Bin sector-independent compressed templates for timing tests."""
from reduce import *
from orbit14013 import centers
from functools import lru_cache
@lru_cache(None)
def tables():
    a=pd.read_csv(B/'orbit14013.csv')
    x=a[a.omit<0]
    q=pd.read_csv(B/'sparse_times.csv')
    w=pd.read_csv(B/'rotations.csv').set_index('name').loc[code('L07352')]
    u=pd.read_csv(B/'turn2.csv')
    u=u[(u.name==code('L07352'))&u.good&~u.block.str.startswith('4V')]
    mid=np.polyfit((u.t-6400)/365.25,(u.p+u.q)/2-.25,1)
    r=pd.read_csv(B/'fourdips.csv').iloc[:5]
    b=pd.read_csv(B/'trials.csv').query("floor==.004 and model=='cosine'").iloc[0]
    return x,w,mid,r,b
def model(name,t,mode='full'):
    T=catalog().loc[code(name)]
    phase=((t-T.E)/T.P)%1
    x,w,mid,r,b=tables()
    if name=='L14013':
        label={'lines':'two_lines','parallel':'parallel'}.get(mode,'eccentric')
        z=x[(x.label==label)&(x.omit==(-1 if mode=='full' else -2))].iloc[0]
        pars=z['a b e_or_q0 omega_or_slope U'.split()].to_numpy(float)
        pair,speed=centers(t,pars,'orbit'if label=='eccentric' else 'linear')
        if mode=='cubic':
            g=pd.read_csv(B/'flex.csv').query("degree==3 and k==2").iloc[0]
            v=np.fromstring(g.coefficients,sep=' ')
            pair=np.array([np.polyval(v[i:i+4],(t-6000)/365.25)for i in [0,4]]).T
            speed=1.;z=z.copy();z.sigma1,z.sigma2,z.depth1,z.depth2=v[-6:-2]
        return phase[:,None]-pair,np.array([z.sigma1,z.sigma2])/speed*np.ones((len(t),2)),np.array([1.,z.depth2/z.depth1])
    if name=='L07352':
        a=(t-6400)/365.25
        M=np.polyval(mid,a)
        s=w.ec*np.cos(2*np.pi*a/w.U)+w.es*np.sin(2*np.pi*a/w.U) if mode=='full' else 0.
        return phase[:,None]-np.array([M-s/2,M+.5+s/2]).T,np.full((len(t),2),.031),np.array([1.,.82])
    y=(t-7000)/365.25
    p=(t-7300.409235)/1.369465
    A=np.polyval(np.polyfit((r.t-7000)/365.25,r.Amid,1),y)/T.P
    G=np.polyval(np.polyfit((r.t-7000)/365.25,r.Bmid,1),y)/1.369465
    s=b.x0*np.cos(2*np.pi*y/b.trial)+b.x1*np.sin(2*np.pi*y/b.trial) if mode=='full' else 0.
    return np.array([phase-A-.009,phase-A-.491,p-G+s/2,p-G-.5-s/2]).T,np.tile([.033,.032,.028,.026],(len(t),1)),np.array([1.,.5,.90,.70])
@lru_cache(None)
def approved():
    return {(r.target,r.sector)for r in pd.read_csv("quality.csv").itertuples() if r.usable}
def prepare(name):
    for path in sorted(V.glob(name+'-s*.npz')):
        d=np.load(path);t=d['t'];Y=d['Y'];s=d['s'];Z=d['Z'].astype(float)
        if (name,int(path.stem.split("-s")[1])) not in approved():continue
        yield int(path.stem.split('-s')[1]),t,Y,s,Z
def run():
    rows=[];ans=[]
    for n in names:
        for k,t,Y,s,Z in prepare(n):
            for m in (['full','early','lines','parallel','cubic'] if n=='L14013' else ['full','constant']):
                phase,width,dep=model(n,t,m)
                X=remove(Z,np.exp(-.5*(delta(phase,0.)/width)**2))
                col=X@dep
                for j in (range(4) if m=='full' else [0]):
                    for tag,v in [('joint',col)]+[(str(i),q)for i,q in enumerate(X.T)]:
                        num=v@Y[:,j]/s[j]**2;den=v@v/s[j]**2
                        rows.append(dict(target=n,sector=k,n=len(t),t=t.mean(),t0=t.min(),t1=t.max(),method=m,ap=j,arm=tag,num=num,den=den))
    a=pd.DataFrame(rows)
    a[(a.ap==0)&(a.method=='full')].to_csv('sectors.csv',index=False,float_format='%.10g')
    rng=np.random.default_rng(132114)
    for key,d in a.groupby(['target','method','ap','arm']):
        for group,u in [('all',d),('post',d[d.t0>10457])]:
            if len(u)<2:continue
            x=u.num.values;r=u.den.values
            beta=x.sum()/r.sum()
            loo=(x.sum()-x)/(r.sum()-r)
            p=(1+sum((rng.choice([-1.,1.],(16384,len(u)))@x)>=x.sum()-1e-8))/16385
            ans.append([*key,group,len(u),u.n.sum(),sum(x>0),beta,loo.min(),loo.max(),x.sum()/np.sqrt(r.sum()),p])
    g=pd.DataFrame(ans,columns='name model ap arm group sectors n pos loss minloss maxloss score flip'.split())
    g.to_csv('projection.csv',index=False,float_format='%.9g')
    print(g.query("ap==0 and (model=='full' or arm=='joint') and group=='all'").round(4).to_string(index=False))
if __name__=='__main__':run()
