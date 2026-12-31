from rotation import study,np,pd
if __name__=='__main__':
    q=pd.read_csv('combined.csv').query("mode=='joint'")
    rows=[]
    for n in q.name:
        base=q[q.name==n].iloc[0]
        for j in range(-3,22):
            a=pd.Series(next(study(n,j)),index=q.columns)
            removed=(base.n_old+base.n_ogle)-(a.n_old+a.n_ogle)
            if removed:
                rows.append([n,j*500,removed,a.success,a.bounds,a.U,a.e,a.gap10849,a.gap11700,a.gap12400])
        d=pd.DataFrame(rows,columns='name start removed success bounds U e gap10849 gap11700 gap12400'.split())
        d.to_csv('removals.csv',index=False,float_format='%.10g')
        x=d[d.name==n]
        print(n,len(x),x.success.sum(),x.bounds.sum(),x.U.min(),x.U.max(),x.U.std(ddof=0)*np.sqrt(len(x)-1),flush=True)
