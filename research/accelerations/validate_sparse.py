"""Stress-test the out-of-training sparse sample against profile choice and time windows."""
from turning import *
def run():
    a=pd.read_csv('sparse_prior.csv')
    rows=[]
    for n in a[a.old_gap.notna()].name:
        R=catalog().loc[n]
        for label,obs in windows(n):
            p=peaks(*obs,R.P,R.E)
            for k,h in [(2,1),(3,3)]:
                z=fit(obs,R.P,R.E,*p[:,0],k=k,smooth=h)
                ok=z['coverage']>=5 and not z['bound'] and z['ok'] and z['se']<.018 and min(z['loss1'],z['loss2'])>1.3*z['noise'] and .22<=z['sep']<=.78 and p[:,3].min()>6
                rows.append(dict(name=n,block=label,k=k,good=ok,**z))
    b=pd.DataFrame(rows);b.to_csv('sparse_stress.csv',index=False,float_format='%.9g')
    q=b[b.good].pivot(index='name',columns=['block','k'],values='sep')
    x=q['early',2]-q['3I',2];y=q['early',3]-q['3I',3]
    print('alternate',y.count(),sum((abs(x)>=.02)&(abs(x-y)<.006)),sum((abs(x)>=.02)&(abs(y)>=.02)&(x*y>0)))
    print(q.loc[x.abs().sort_values(ascending=False).index[:6]].round(4).to_string())
    d=b[b.name.isin(x.abs().nlargest(7).index)&(b.k==2)]
    print(d[d.good].groupby('block').size())
    v=[]
    for n in x.abs().nlargest(7).index:
        v+=each(n)
    pd.DataFrame(v).to_csv('sparse_times.csv',index=False,float_format='%.9g')
if __name__=='__main__':run()
