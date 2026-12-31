"""Post hoc difference maps for the dominant and half-frequency signals."""
from octave import design
from detest import sectors,least_squares
import numpy as np
import pandas as pd
def pos(r,a):
    data=[]
    for j,d in sectors(r.Index):
        t=d['t'];F=d['M'].astype(float);w=d['s'][0]
        y=d['Y'][:,0]
        X=design(t,r.f,a)
        H=np.linalg.pinv(X);v=H@y;B=H@F
        for label,i in [('primary',[2,12]),('dominant',[21,25]),('half',[29,30])]:
            amp=np.linalg.norm(v[i])
            im=v[i]@B[i]/amp
            data.append((label,j,d['x'],d['y'],im,amp,w/len(t)**.5))
    for k in ['primary','dominant','half']:
        sel=[u for u in data if u[0]==k]
        s,x,y,z,A,E=map(np.array,zip(*[u[1:]for u in sel]))
        def fit(j):
            m=j[:,None]&(x*x+y*y<55**2)
            ix=np.where(m)[0]
            def cost(p):
                a,b,c,d,g=p
                return (z[m]-A[ix]*(c*np.exp(-.5*((x[m]-a)**2+(y[m]-b)**2)/g**2)+d))/E[ix]
            return least_squares(cost,[0,0,.34,0,13],bounds=([-38,-38,0,-.5,6],[38,38,4,.5,28])).x
        q=fit(s>0);sig=np.array([fit(s!=j)for j in s]).std(0)*np.sqrt(len(s)-1)
        yield [r.Index,k,a,*q,*sig[:2]]

if __name__=='__main__':
    q=pd.read_csv('octave.csv').query("obs=='OGLE' and block==2").set_index('name')
    a=pd.read_csv('second.csv',index_col='name').loc[q.index]
    rows=[v for r in a.itertuples()for v in pos(r,q.loc[r.Index,'freq'])]
    d=pd.DataFrame(rows,columns='name which freq east north peak base width jack_e jack_n'.split())
    d.to_csv('halfmap.csv',index=False,float_format='%.8g')
    print(d.to_string(index=False))
