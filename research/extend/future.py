"""Rerank from early disk photometry alone. Avoid later brightness when choosing the sample."""
from driftsearch import *
def search():
    d=load('gd',4)
    q=d[(d.band=='I')&(d.n>=130)&(d.minimum<8100)&(d.maximum>9600)].set_index('name').join(cat('gd'))
    q=q[(q.P>=.15)&(q.P<2)&(q.A>.06)&q.E.notna()].copy()
    buf=raw('gd',4).copy()
    buf['s'][buf['t']>=940000000]=0
    print(len(q),flush=True)
    tables=[]
    for k in range(0,len(q),10000):
        b=q.iloc[k:k+10000]
        arr=sweep(buf,b.start.values,b.n.values,b.P.values,b.E.values)
        tables.append(pd.DataFrame(arr,index=b.index,columns='kept T time before after amp linear quad error step'.split()))
        if k%50000==0:print(k,flush=True)
    a=pd.concat(tables).join(q[['P','E','I']])
    a['score']=abs(a.quad)/np.hypot(a.error,.001)
    a=a[(abs(a.step)<.002)&(a.amp>2*a.after)&(a.score>5)]
    a.sort_values('score',ascending=False).to_csv(W/'ranked.csv',float_format='%.11g')
    top=a.nlargest(200,'score')
    top.to_csv('early_sample.csv',float_format='%.11g')
    print(len(a),len(top),flush=True)
    pd.DataFrame([[len(q),len(a),len(top)]],columns=['attempts','passing','trial']).to_csv('early_log.csv',index=False)
if __name__=='__main__':search()
