"""Can two deep Gaia visits account for the contradictory fitted period?"""
import numpy as np
import pandas as pd
def run():
    data=pd.read_csv('reversal_detail.csv')
    q=data.query("tag=='5881' and band=='g'").sort_values('loss',ascending=False)
    d=q.time.iloc[0]-q.time.iloc[1]
    print(d,d/1.8191424,d*2.01131606412)
    rows=[]
    for n in [0,1,2,3]:
        u=q.iloc[n:]
        for k in ['gaia','ogle','early']:
            x=u[k].to_numpy()
            y=u.loss.to_numpy()
            r=np.corrcoef(x,y)[0,1]
            X=np.column_stack([np.ones(len(x)),x])
            B=np.linalg.lstsq(X,y,rcond=None)[0]
            rows.append([n,k,len(y),r,B[1],np.std(y-X@B),np.std(y-x),np.sum(x*x)/np.sum(q[k]**2)])
    a=pd.DataFrame(rows,columns='removed model n corr slope rms unscaled_rms predicted_power_fraction'.split())
    a.to_csv('alias.csv',index=False,float_format='%.9g')
    print(a.round(4).to_string(index=False))
if __name__=='__main__':run()
