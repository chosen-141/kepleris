from bulge_targets import *
def run():
    rows=[]
    for e in pd.read_csv('bulgetargets.csv',index_col=0).itertuples():
        n=e.Index
        if not (V/(n+'.dat')).exists():continue
        if e.reason!='eccentric':continue
        for v,(t,y,s)in [(2,curve(n,2)),(3,curve(n,3)),(4,late(n))]:
            if len(t)<130:continue
            for j in range(max(1,min(8,len(t)//230))):
                h=np.array_split(np.argsort(t),max(1,min(8,len(t)//230)))[j]
                d=t[h],y[h],s[h]
                z=peaks(*d,e.P,e.E)
                if z[:,3].min()<6:continue
                for k,b in [(2,1),(3,3)]:
                    q=fit(d,e.P,e.E,*z[:,0],k,b)
                    good=q['ok'] and q['bound']==0 and q['coverage']>=3 and q['se']<.01 and min(q['loss1'],q['loss2'])>3*q['noise']
                    rows.append(dict(name=n,v=v,part=j,k=k,good=good,**q))
    a=pd.DataFrame(rows);a.to_csv(V/'seasons.csv',index=False)
    z=a[a.good&(a.k==2)].copy()
    for n,g in z.groupby('name'):
        if len(g)>=5 and g.sep.max()-g.sep.min()>.007:
            print(n,len(g),'p q sep',*[round(u,4)for u in [g.p.iloc[-1]-g.p.iloc[0],g.q.iloc[-1]-g.q.iloc[0],g.sep.iloc[-1]-g.sep.iloc[0]]],round(g.t.corr(g.sep),3))
    print(a[(a.name=='OGLE-BLG-ECL-116892')&(a.k==2)][['v','n','t','p','q','sep','se','wp','wq','loss1','loss2','good']].round(4).to_string(index=False))
    a[a.name.str[-6:].isin('116892 197919 074538 139689 108359 302994 089127 164868'.split())].to_csv('seasons.csv',index=False,float_format='%.7g')
if __name__=='__main__':run()
