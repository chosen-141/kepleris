"""Historical separation changes as predictors, no late-epoch selection on amplitude of change."""
from bridge import *
def measure(d,r):
    a=peaks(*d,r.P,r.E)
    if min(a[:,3])<=6:return
    f=fit(d,r.P,r.E,*a[:,0])
    if not (f['coverage']>=5 and not f['bound'] and f['ok'] and f['se']<.018 and min(f['loss1'],f['loss2'])>1.3*f['noise'] and .22<=f['sep']<=.78):return
    return f
def one(n):
    r=catalog().loc[n]
    a=series(n,'3I')
    if len(a[0])<150:return 'thin',None
    y=measure(a,r)
    if y is None:return 'old_fail',None
    t,m,s=series(n)
    j=t<7400
    u=measure((t[j],m[j],s[j]),r)
    if u is None:return 'early_fail',None
    delta=u['sep']-y['sep']
    strength=abs(delta)/np.sqrt(y['se']**2+u['se']**2+.003**2)
    if not (.018<=abs(delta)<=.13 and strength>5):return 'small',None
    j=t>=9000
    pred=delta*(t[j].mean()-u['t'])/(u['t']-y['t'])
    v=measure((t[j],m[j],s[j]),r)
    row=dict(name=n,ra=r.ra,dec=r.dec,old=r.old,P=r.P,n3=y['n'],n4=u['n'],nlate=sum(j),t3=y['t'],t4=u['t'],tlate=t[j].mean(),sep3=y['sep'],sep4=u['sep'],se3=y['se'],se4=u['se'],score=strength,step=pred,late=v['sep'] if v else np.nan,se=v['se'] if v else np.nan)
    return 'measured' if v else 'late_fail',row
def survey():
    v=pd.read_csv(C/'split.csv').set_index('name').join(catalog())
    j=oldcat()
    v=v.join(j,on='old')
    v['dist']=np.linalg.norm(xyz(v.ra,v.dec)-xyz(v.ra0,v.dec0),axis=1)*206264.806
    q=v[v.dist<1]
    print('matched',len(q),flush=True)
    series(q.index[0]);series(q.index[0],'3I')
    with mp.get_context('fork').Pool(3)as pool:
        rows=[];status=[]
        for i,(n,(k,out)) in enumerate(zip(q.index,pool.imap(one,q.index,chunksize=15))):
            status.append((n[5:8],k))
            if out:rows.append(out)
            if not i%1000:print(i,flush=True)
    table=pd.DataFrame(status,columns=['cloud','status']).value_counts().rename('n').reset_index()
    table.to_csv('pipeline.csv',index=False)
    pd.DataFrame(rows).to_csv(C/'front.csv',index=False,float_format='%.10g')
    print(table)
if __name__=='__main__':survey()
