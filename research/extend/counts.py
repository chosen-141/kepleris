"""Union IDs, recheck prefilters and count frames reaching the fitting stages."""
from driftsearch import W,np,pd,cat,raw,load,njit
@njit
def check(x,ix,n,m,is_fft):
    yes=np.zeros(len(n),np.bool_)
    for k in range(len(n)):
        v=x[ix[k]:ix[k]+n[k]]
        if is_fft:
            limit=min(220.,3*max(1,np.sort(v['s'])[len(v)//2])+10)
            ok=(v['s']>0)&(v['s']<limit)&(np.abs(v['m']*.001-m[k])<1.2)
            t=np.sort(v['t'][ok])*.00001;j=int(len(t)*.6)
            yes[k]=len(t)>=275 and t[j-1]-t[0]>=330 and t[-1]-t[j]>=180
        else:
            t=v['t'][(v['m']>9000)&(v['m']<25000)&(v['s']>0)&(v['s']<=300)]*1.e-5
            yes[k]=len(t)>=85 and np.ptp(t)>=800
    return yes
seen=set();series=set();rows=[]
for f,v in [('gd',4),('gd',3),('blg',3),('fft',4)]:
    if f=='fft':
        d=pd.read_csv(W/'index',sep=' ',names=['name','start','n','P','I']).set_index('name')
    else:
        q=load(f,v);q=q[(q.band=='I')&(q.n>=85)&(q.maximum-q.minimum>=800)].set_index('name').join(cat(f))
        d=q[(q.P>=.15)&(q.P<2)&(q.A>.06)&q.E.notna()]
    use=check(raw('gd' if f=='fft' else f,v),d.start.values,d.n.values,d.I.values,f=='fft')
    a=d[use];new=[(n,v) not in series for n in a.index]
    seen.update(a.index);series.update((n,v) for n in a.index)
    rows.append([f,v,len(d),len(a),sum(new),a.n[new].sum(),len(series),len(seen)])
d=pd.DataFrame(rows,columns='search version screened fitted additional_series additional_input_rows series_union id_union'.split())
print(d.to_string(),d.additional_input_rows.sum())
d.to_csv('counts.csv',index=False)
