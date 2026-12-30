"""A duration-only predictor of changes in separation between two disjoint datasets."""
from forecast import *
def work(n):
    r=catalog().loc[n]
    a=series(n,'3I')
    if len(a[0])<150:return
    y=measure(a,r)
    if y is None:return
    t,m,s=series(n);j=t<7400
    d=(t[j],m[j],s[j])
    u=measure(d,r)
    if u is None:return
    j=t>=9000
    v=measure((t[j],m[j],s[j]),r)
    if v is None:return
    alt=fit(d,r.P,r.E,*peaks(*d,r.P,r.E)[:,0],k=3,smooth=3)
    ok=alt['coverage']>=5 and not alt['bound'] and alt['ok'] and alt['se']<.018 and min(alt['loss1'],alt['loss2'])>1.3*alt['noise'] and .22<=alt['sep']<=.78
    width=lambda z:(z['wq']-z['wp'])/(z['wq']+z['wp'])
    return dict(name=n,ra=r.ra,dec=r.dec,P=r.P,I=r.I,n0=y['n'],n1=u['n'],n2=v['n'],w=width(u),alt=width(alt) if ok else np.nan,
                sep3=y['sep'],early=u['sep'],late=v['sep'],e3=y['se'],e1=u['se'],e2=v['se'],wp=u['wp'],wq=u['wq'],depth1=u['loss1'],depth2=u['loss2'])
def run():
    v=pd.read_csv(C/'split.csv').set_index('name').join(catalog())
    v=v.join(oldcat(),on='old')
    v['dist']=np.linalg.norm(xyz(v.ra,v.dec)-xyz(v.ra0,v.dec0),axis=1)*206264.806
    q=v[v.dist<1]
    flips=pd.read_csv(C/'bridge.csv')
    exclude=set(flips[(flips.stable)&(flips.backscore<-3)].name)
    series(q.index[0]);series(q.index[0],'3I')
    with mp.get_context('fork').Pool(4)as pool:
        rows=[]
        with (C/'width.partial').open('w') as f:
            for i,out in enumerate(pool.imap(work,q.index,chunksize=16)):
                if out:
                    out['reversal']=out['name'] in exclude
                    f.write(json.dumps(out)+'\n');rows.append(out)
                if i%1000==0:print(i,len(rows),flush=True);f.flush()
    x=pd.DataFrame(rows);print(x.groupby('reversal').size())
    x.to_csv(C/'width.csv',index=False,float_format='%.10g')
    for i,j in enumerate(range(0,len(x),520)):
        x.iloc[j:j+520].to_csv('atlas/width'+str(i+1)+'.csv',index=False,float_format='%.9g')
if __name__=='__main__':run()
