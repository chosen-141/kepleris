"""Detect variable eclipse morphology across epochs. Save all ranks locally."""
from stars import *
from refit import peaks,fit
def ii(f,v):
    d=diag(f,v)
    return d[d.band=='I'].set_index('name')
def subset(a,k):
    q=a.filter(regex=k+'$').copy()
    q.columns=[n[:-1] for n in q]
    return q
def get(n,b,band='I'):
    t,m,s=curve(n,int(b[0]),band)
    use=np.ones(len(t),bool) if len(b)==1 else (t<9000 if b[1]=='a' else t>=9000)
    return t[use],m[use],s[use]
def compare(f,v,u,x,y):
    a=x.add_suffix('L').join(y.add_suffix('R'),how='inner')
    a=a[(a.nL>=60)&(a.nR>=60)&(a.seL>0)&(a.seR>0)]
    a=a.join(cat(f))
    a['dmag']=a.mR-a.mL
    a['ratio']=(a.ampR+.001)/(a.ampL+.001)
    a['strength']=(a.ampR-a.ampL)/np.hypot(a.seL,a.seR)
    a['extreme']=abs(a.strength)*abs(np.log(a.ratio))
    a['era']=f+v+u
    b=a[(abs(a.dmag)<.08)&(abs(a.strength)>5)&(abs(a.ampR-a.ampL)>.02)&(a.P>.21)&(a.P<60)].sort_values('extreme',ascending=False)
    print(f,v,u,'overlap',len(a),'amp',len(b),flush=True)
    print(b[['P','ampL','ampR','rmsL','rmsR','strength','dmag']].head(7).round(4).to_string(),flush=True)
    return a,b
def check(f,v,u,a):
    r=a[(a.P>.65)&(a.P<60)&(a.A>.06)&(a.B>.035)&(a.nL>=90)&(a.nR>=90)]
    rows=[];fits=[]
    for e in r.itertuples():
        n=e.Index
        z=[get(n,k)for k in [v,u]]
        g=np.array([peaks(*d,e.P,e.E) for d in z])
        i,j=g[1,:,0]-g[0,:,0]
        D=j-i
        rank=abs(D)/(.002+np.linalg.norm(g[:,:,1]/np.maximum(g[:,:,3],1)))
        if g[:,:,3].min()<6 or abs(D)<.018 or abs(i+j)>.11 or rank<3:continue
        rows.append([n,v,u,D,rank,*g[:,:,0].ravel()])
        for k,s in [(2,1),(3,3)]:
            for era,d,h in zip([v,u],z,g):
                try:fits.append(dict(name=n,left=v,right=u,era=era,k=k,**fit(d,e.P,e.E,*h[:,0],k,s)))
                except ValueError:continue
    print(f,v,u,'split trial',len(r),len(rows),flush=True)
    return fits
def screen_field(f):
    b=[];c=[];x=ii(f,3)
    if f=='gd':
        y=ii(f,4)
        groups=[('3','4a',subset(x,'0'),subset(y,'0')),('3','4b',subset(x,'0'),subset(y,'1')),('4a','4b',subset(y,'0'),subset(y,'1'))]
    else:groups=[('2','3',subset(ii(f,2),'0'),subset(x,'0'))]
    for v,u,l,r in groups:
        a,m=compare(f,v,u,l,r);b.append(m)
        c.extend(check(f,v,u,a))
    d=pd.concat(b);d.to_csv(V/(f+'amp.csv'))
    q=d.groupby('era').head(20)
    q.join(extra(f,set(q.index))).to_csv(f+'amp.csv',float_format='%.7g')
    p=pd.DataFrame(c)
    if p.empty:return
    p.to_csv(V/(f+'split.csv'),index=False)
    a=p[(p.bound==0)&(p.coverage>=3)&p.ok&(p.loss1>4*p.noise)&(p.loss2>3*p.noise)].set_index(['name','left','right','k'])
    g=a[a.era==a.index.get_level_values('left')].join(a[a.era==a.index.get_level_values('right')],lsuffix='a',rsuffix='b',how='inner')
    g['D']=g.sepb-g.sepa
    g['score']=abs(g.D)/np.sqrt(.001**2+g.sea**2+g.seb**2)
    r=g.xs(2,level=3).join(g.xs(3,level=3)[['D','score']].add_suffix('3'),how='inner')
    r=r[(r.score>4)&(r.score3>3)&(abs(r.D-r.D3)<.01)&(abs(r.D)>.013)&(abs(r.pb-r.pa+r.qb-r.qa)<.065)].sort_values('score',ascending=False).reset_index().set_index('name')
    print('keepers',len(r),flush=True)
    r=r.join(cat(f)).join(extra(f,set(r.index)));r.to_csv(f+'split.csv',float_format='%.8g')
    print(r[['P','left','right','D','D3','score','pa','pb','qa','qb','remark']].head(12).round(4).to_string(),flush=True)
if __name__=='__main__':screen_field(sys.argv[1])
