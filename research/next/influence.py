"""Check which late observations have leverage on the geometric forecast."""
from stars import curve,V,cat
from disks import visible, gap, least_squares
import numpy as np
import pandas as pd
def run():
    n='OGLE-GD-ECL-005881'
    r=cat('gd').loc[n];parts=[]
    for j in [3,4]:
        t,m,s=curve(n,j)
        y=1-10**(-.4*(m-np.median(m)))
        parts.append(np.column_stack([t,((t-r.E)/r.P)%1,y,s*(1-y),t*0+j]))
    t,p,y,s,c=np.vstack(parts).T
    X=np.column_stack([c==3,c==4,np.cos(4*np.pi*p),np.sin(4*np.pi*p),np.cos(2*np.pi*p),np.sin(2*np.pi*p)])
    a=pd.read_csv('reversal_models.csv',index_col='mode').loc['base']
    seed=a['b a e w U i R A B quad'.split()].to_numpy(float)
    cases=[('row',t[i],np.arange(len(t))!=i)for i in np.where(t>=9000)[0]]
    cases+=[('block',float(j*500),t//500!=j)for j in np.unique(t[c==4]//500)]
    fits=[]
    for kind,day,use in cases:
        W=1/np.hypot(.007,s[use])
        B=X[use];D=np.linalg.pinv(B*W[:,None])*W
        tt,pp,ff=t[use],p[use],y[use]
        def cost(x):
            f=ff-visible(tt,pp,np.r_[x,0.],.85,.4)
            return W*(f-B@(D@f))
        q=least_squares(cost,seed[:9],bounds=([-.03,-.015,.003,-2.8,10,68,.14,.015,.015],[.15,.015,.48,2.,300,89.9,.57,1,1]),max_nfev=75,loss='soft_l1',f_scale=2,x_scale='jac')
        z=q.x
        g=gap(np.array([8598,10948,11700,12400]),6000,z[2],np.degrees(z[3]),z[4],z[5])
        fits.append([kind,day,sum(~use),q.success,sum(abs(q.active_mask)),q.cost,*z,*g])
    d=pd.DataFrame(fits,columns='kind day removed success bound cost b a e w U i R A B day8598 day10948 day11700 day12400'.split())
    d.to_csv('influence.csv',index=False,float_format='%.10g')
    print(d.groupby('kind')[['success','bound','U','day10948','day11700']].agg(['min','max']).to_string())
if __name__=='__main__':run()
