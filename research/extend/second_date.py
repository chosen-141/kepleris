"""Third forecast panel. Disk IV, day 8150. Same rule and no stars from the other panels."""
from transfer import *
def run():
    ban=set(pd.read_csv(W/'ranked.csv').name)|set(pd.read_csv('transfer.csv').name)
    q=load('gd',4)
    q=q[(q.band=='I')&(q.n>=130)&~q.name.isin(ban)].set_index('name').join(cat('gd'))
    b=q[(q.P>=.15)&(q.P<2)&(q.A>.06)&q.E.notna()&(q.minimum<7350)&(q.maximum>=8150)]
    arr=raw('gd',4).copy()
    arr['s'][arr['t']>=815000000]=0
    out=[];selected_count=0
    for i in range(0,len(b),10000):
        c=b.iloc[i:i+10000]
        a=pd.DataFrame(sweep(arr,c.start.values,c.n.values,c.P.values,c.E.values),index=c.index,columns='kept T time before after amp linear quad error step'.split()).join(c[['P','E']])
        a['score']=abs(a.quad)/np.hypot(a.error,.001)
        selected=a[(abs(a.step)<.002)&(a.amp>2*a.after)&(a.score>5)]
        selected_count+=len(selected)
        for n,r in selected.iterrows():
            t,m,s=curve(n,4);j=t<8150;late=~j&(s<3*np.median(s[j])+.01)
            if sum(late)<40:continue
            modes,_,_=models(r,t[j],m[j],s[j],t[late],[r.linear,r.quad])
            delta=(t[late]-max(t[j]))/np.ptp(t[j])
            out.append([n,r.P,r.score,j.sum(),sum(late),np.median(delta),*[np.median(abs(m[late]-x))for x in modes]])
        print(i,len(b),selected_count,len(out),flush=True)
    pd.DataFrame([[len(b),selected_count,len(out)]],columns='attempted selected scored'.split()).to_csv('date_log.csv',index=False)
    d=pd.DataFrame(out,columns='name P score train test horizon linear quad frozen tangent'.split())
    for k in range(0,len(d),700):d.iloc[k:k+700].to_csv(f'day8150_{k//700}.csv',index=False,float_format='%.8g')
    print(len(d),d.test.sum(),d.linear.median())
    for m in ['frozen','quad','tangent']:print(m,sum(d[m]<d.linear),d[m].median())
if __name__=='__main__':run()
