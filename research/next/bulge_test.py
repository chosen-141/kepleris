from bulge_targets import *
def run():
    rows=[]
    r=pd.read_csv('bulgetargets.csv',index_col=0)
    for n in pd.read_csv('bulgeinputs.csv').name:
        e=r.loc[n]
        for v,(t,m,s)in [(2,curve(n,2)),(3,curve(n,3)),(4,late(n))]:
            if len(t)<80:continue
            h=peaks(t,m,s,e.P,e.E)
            # A separate statistic for global depth range.
            for k,z in [(2,1),(3,3)]:
                try:
                    q=fit((t,m,s),e.P,e.E,*h[:,0],k,z)
                    rows.append(dict(name=n,v=v,k=k,I=np.median(m),range=np.quantile(m,.97)-np.quantile(m,.2),**q))
                except ValueError:continue
    a=pd.DataFrame(rows)
    a.to_csv('bulgefits.csv',index=False,float_format='%.7g')
    good=a[(a.loss1>4*a.noise)&(a.loss2>3*a.noise)&a.ok&(a.bound==0)&(a.coverage>=4)].set_index(['name','k'])
    g=good[good.v==3].join(good[good.v==4],lsuffix='a',rsuffix='b',how='inner')
    g['D']=g.sepb-g.sepa;g['score']=abs(g.D)/np.sqrt(.001**2+g.sea**2+g.seb**2)
    q=g.xs(2,level=1).join(g.xs(3,level=1)[['D','score']].add_suffix('3'),how='inner').join(r[['P','remark','reason']])
    q=q.sort_values('score',ascending=False)
    print(len(q));print(q[['P','D','D3','score','pa','pb','qa','qb','remark']].head(9).round(4).to_string())
    h=a[a.k==2].pivot(index='name',columns='v',values='range').join(r[['P','I','remark']]);h['dif']=h[4]-h[3]
    print(h.nlargest(5,'dif').round(3).to_string())
if __name__=='__main__':run()
