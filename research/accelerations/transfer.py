"""Rank unmatched systems and a separate sample of late-sparse targets."""
from forecast import *
from rank_changes import data,HistGradientBoostingClassifier
def examine(n):
    r=catalog().loc[n]
    if not np.isfinite(r.P+r.E) or r.P<=0:return
    t,m,s=series(n);j=t<7400;k=t>=9000
    if j.sum()<90:return
    d=measure((t[j],m[j],s[j]),r)
    if d is None:return
    row=dict(name=n,ra=r.ra,dec=r.dec,P=r.P,I=r.I,old=r.old,note=r.note,early_n=j.sum(),late_n=k.sum(),t0=t[j].min(),t1=t[j].max(),early=d['sep'],
             wp=d['wp'],wq=d['wq'],depth1=d['loss1'],depth2=d['loss2'],se=d['se'])
    if k.sum()>=90:
        v=measure((t[k],m[k],s[k]),r)
        if v:row.update(late=v['sep'],err=v['se'])
    return row
def evaluate():
    a=data()
    u=pd.read_csv(C/'unmatched.csv')
    assert not set(a.name)&set(u.name)
    u['size']=u.wp+u.wq;u['ecc']=abs(u.early-.5);u['asym']=abs(u.wq-u.wp)/u['size']
    u['depth']=u.depth1+u.depth2;u['contrast']=abs(u.depth1-u.depth2)/u.depth
    fields=['size','ecc','asym','depth','contrast','P']
    model=HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=8,learning_rate=.055,l2_regularization=2,min_samples_leaf=35,early_stopping=False,random_state=410)
    model.fit(a[fields],a.y)
    u['score']=model.predict_proba(u[fields])[:,1]
    u=u.sort_values(['score','name'],ascending=[False,True])
    v=u[u.late_n>=90];z=u[u.late_n<90]
    print('scored',len(v),len(z),flush=True)
    cols=['name','ra','dec','P','I','old','note','early_n','late_n','t0','t1','early','wp','wq','depth1','depth2','se','score']
    z.iloc[:100][cols].to_csv('priorities.csv',index=False,float_format='%.9g')
    z.iloc[:100][cols].to_json('priorities.json',orient='records',indent=1,double_precision=9)
    for i in range(0,len(v),510):
        v.iloc[i:i+510][cols+['late','err']].to_csv('atlas/test'+str(i//510+1)+'.csv',index=False,float_format='%.9g')
    from sklearn.metrics import roc_auc_score,average_precision_score
    rows=[]
    for label,g in [('both',v),('LMC',v[v.name.str[5:8]=='LMC']),('SMC',v[v.name.str[5:8]=='SMC'])]:
        for key in ['score','ecc']:
            h=g.sort_values([key,'name'],ascending=[False,True])
            top=h.iloc[:100].dropna(subset=['late'])
            b=h.dropna(subset=['late'])
            y=(abs(b.late-b.early)>=.020).to_numpy()
            q=int(np.ceil(len(b)*.10))
            rows.append(dict(group=label,method=key,scored=len(g),unknown=len(g)-len(b),valid=len(y),changes=y.sum(),frequency=y.mean(),top100valid=len(top),top100hits=sum(abs(top.late-top.early)>=.02),top_n=q,hits=y[:q].sum(),precision=y[:q].mean(),recall=y[:q].sum()/y.sum(),auc=roc_auc_score(y,b[key]),ap=average_precision_score(y,b[key])))
    f=pd.DataFrame(rows)
    f.to_csv('transfer.csv',index=False,float_format='%.9g');print(f.round(4).to_string(index=False))
def run():
    a=catalog();v=a[a.subtype=='NC'].join(oldcat(),on='old')
    v['dist']=np.linalg.norm(xyz(v.ra,v.dec)-xyz(v.ra0,v.dec0),axis=1)*206264.806
    ids=set(pd.read_csv(C/'split.csv').name)
    todo=[n for n,r in v.dist.items()if not r<1 or n not in ids]
    print('extra',len(todo),'unmatched screen',len(ids&set(todo)),flush=True)
    series(todo[0])
    with mp.get_context('fork').Pool(4)as pool:
        rows=[]
        with (C/'unmatched.partial').open('w')as f:
            for i,out in enumerate(pool.imap(examine,todo,chunksize=30)):
                if out:
                    f.write(json.dumps(out,default=lambda v:v.item())+'\n');rows.append(out)
                if i%3000==0:print(i,len(rows),flush=True);f.flush()
    pd.DataFrame(rows).to_csv(C/'unmatched.csv',index=False,float_format='%.10g')
if __name__=='__main__':
    if '--score-only' not in sys.argv:run()
    evaluate()
