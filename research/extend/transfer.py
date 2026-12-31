"""Second date split, on OGLE-III. See TRANSFER.md."""
from driftsearch import W,load,raw,cat,sweep,pd,np
from cadence import models,curve
def run():
    ban=set(pd.read_csv(W/'ranked.csv').name)|set(pd.read_csv('blg3_top.csv').head(75).name)
    out=[];stages=[]
    for f in ['gd','blg']:
        q=load(f,3)
        q=q[(q.band=='I')&(q.n>=130)&~q.name.isin(ban)].set_index('name').join(cat(f))
        b=q[(q.P>=.15)&(q.P<2)&(q.A>.06)&q.E.notna()]
        arr=raw(f,3).copy()
        arr['s'][arr['t']>=430000000]=0
        a=pd.DataFrame(sweep(arr,b.start.values,b.n.values,b.P.values,b.E.values),index=b.index,columns='kept T time before after amp linear quad error step'.split()).join(b[['P','E']])
        a['score']=abs(a.quad)/np.hypot(a.error,.001)
        selected=a[(abs(a.step)<.002)&(a.amp>2*a.after)&(a.score>5)]
        n0=len(out)
        for n,r in selected.iterrows():
            t,m,s=curve(n,3)
            j=t<4300;late=~j&(s<3*np.median(s[j])+.01)
            if sum(late)<40:continue
            modes,_,_=models(r,t[j],m[j],s[j],t[late],[r.linear,r.quad])
            out.append([n,f,r.P,r.score,j.sum(),sum(late),*[np.median(abs(m[late]-x))for x in modes]])
        stages.append([f,len(b),len(selected),len(out)-n0])
    pd.DataFrame(stages,columns='region attempted selected scored'.split()).to_csv('transfer_log.csv',index=False)
    d=pd.DataFrame(out,columns='name field P score train test linear quad frozen tangent'.split())
    d.to_csv('transfer.csv',index=False,float_format='%.8g')
    for label,a in list(d.groupby('field'))+[('all',d)]:
        print(label,len(a),a.test.sum(),a.linear.median())
        for m in ['frozen','quad','tangent']:print(m,sum(a[m]<a.linear),a[m].median())
if __name__=='__main__':run()
