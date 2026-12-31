"""Let both residual sinusoids choose their own phases in each band."""
import numpy as np
import pandas as pd
def run():
    d=pd.read_csv('gaia_prediction.csv')
    rows=[]
    f=2.126412341
    for band,u in d.groupby('band'):
        t,y,p=u[['time','loss','orbital']].values.T
        tt=(t-8000)*2*np.pi
        def modes(fs):
            phase=tt[:,None]*np.array(fs)
            return np.column_stack([np.cos(phase),np.sin(phase)])
        cells=np.unique(t//4)
        for m in [0,2,4]:
            H=modes(1.184425*np.arange(1,m+1))
            X=np.column_stack([t*0+1,p,H,modes([f,f/2])])
            group=t//4
            beta=np.array([np.linalg.lstsq(X[group!=j],y[group!=j],rcond=None)[0] for j in [-1,*cells]])
            for i,k in enumerate(['strong','weak']):
                c=beta[:,-4+i]+1j*beta[:,-2+i]
                c0=np.linalg.lstsq(modes([f/(1+i)]),u[k],rcond=None)[0]
                phase=np.angle(c[0]/(c0[0]+1j*c0[1]))/(2*np.pi)
                rows.append([band,k,m,abs(c[0]),phase,np.min(abs(c[1:])),np.max(abs(c[1:]))])
    z=pd.DataFrame(rows,columns='band component n_harmonics amplitude phase_offset min_omit max_omit'.split())
    z.to_csv('freephase.csv',index=False,float_format='%.9g')
    print(z[z.component=='weak'].round(6).to_string(index=False))
if __name__=='__main__':run()
