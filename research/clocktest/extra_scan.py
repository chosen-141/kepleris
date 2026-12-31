"""Additional exploratory screen on disk and SMC. Inspect rates passing the original bin cut."""
from cloud import *
from stars import cat,load,curve
rows=[];summary=[]
for field in ['smc','gd']:
    if field=='smc':
        d=merged('4');d=d[d.index.str.contains('SMC')].rename(columns={'D1':'A','D2':'B'})
    else:d=load('gd',4).set_index('name').join(cat('gd'))
    d=d[(d.band=='I')&(d.n>=600)&(d.P>=.15)&(d.P<6)&(d.A>.065)&(d.B>.015)&d.E.notna()]
    d=d[~d.index.duplicated()]
    npts=good=maximum=0
    for n,r in d.iterrows():
        data=series(n,'4I') if field=='smc' else curve(n,4)
        npts+=len(data[0])
        q=phases(*data,r.P,r.E,182.625)
        maximum=max(maximum,len(q[q[:,2]<.025]))
        a=phases(*data,r.P,r.E,115.)
        a=a[a[:,2]<.025]
        if len(a)<10 or np.ptp(a[:,0])<1900:continue
        t,y,s=a[:,:3].T
        z=scan(t,np.unwrap(y,period=.5),s)
        if z is None:continue
        good+=1
        rows.append([n,r.P,r.E,*z])
    summary.append([field,len(d),npts,maximum,good])
    print(summary[-1],flush=True)
a=pd.DataFrame(rows,columns='name P E period amp r2 score residual bins span'.split())
a['rank']=a.score/np.maximum(1.,a.residual)
a=a.sort_values('rank',ascending=False)
a.groupby(a.name.str[:8]).head(75).to_csv('other_rank.csv',index=False,float_format='%.9g')
pd.DataFrame(summary,columns='field targets measurements max_original_bins searched'.split()).to_csv('other_log.csv',index=False)
print(a.head(3))
