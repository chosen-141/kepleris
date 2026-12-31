"""Joint matched-visit block bootstrap of Gaia component colour amplitudes."""
import numpy as np
import pandas as pd
def run():
    a=pd.read_csv('gaia_prediction.csv')
    a['day']=a.time.round(2)
    d=a[a.band=='bp'].copy()
    # nearest red visit, within 0.001 day
    b=a[a.band=='rp'].copy()
    x=pd.merge_asof(d.sort_values('time'),b.sort_values('time'),on='time',tolerance=.001,direction='nearest',suffixes=('_b','_r')).dropna()
    g=np.unique(np.floor(x.time/4),return_inverse=True)[1]
    rows=[];rng=np.random.default_rng(75003)
    idx=np.arange(max(g)+1)
    H=np.eye(len(idx))[g]
    weights=rng.multinomial(len(idx),np.ones(len(idx))/len(idx),size=12000)
    weights=np.vstack([np.ones(len(idx)),weights])
    for model in ['fixed','flex']:
        results=[]
        for tag in ['b','r']:
            y=x['loss_'+tag].values
            cols=[np.ones(len(x)),x['orbital_'+tag].values]
            if model=='flex':
                z=(x.time.values-8000)*1.184425*4*np.pi
                cols.extend([np.cos(z),np.sin(z)])
            X=np.column_stack([*cols,x['strong_'+tag],x['weak_'+tag]])
            gram=np.einsum('ij,ik,il->ljk',X,X,H)
            rhs=H.T@(X*y[:,None])
            xx=np.einsum('ij,jkl->ikl',weights,gram)
            xy=weights@rhs
            beta=np.linalg.solve(xx,xy[:,:,None])[:,:,0]
            results.append(beta[:,-2:])
        for i,name in enumerate(['strong','weak']):
            arr=results[0][:,i]-results[1][:,i]
            rows.append([model,name,len(x),len(idx),results[0][0,i],results[1][0,i],arr[0],*np.quantile(arr[1:],[.025,.975]),np.mean(arr[1:]<=0)])
    f=pd.DataFrame(rows,columns='model component pairs blocks blue red difference low high fraction_le_zero'.split())
    f.to_csv('color.csv',index=False,float_format='%.9g')
    print(f.round(4).to_string(index=False))
if __name__=='__main__':run()
