"""Spacecraft comparison of OGLE-only clocks. Predict each sector with scale fitted on the others."""
from independent import *
def profiles(v):
    r,d,b=ephem(v)
    m=linear(prepared(code(v)),r)
    grid=np.arange(2048)/2048
    f=10**(-.4*(basis(grid,1,range(1,9))@m[1]))
    c=np.linalg.lstsq(basis(grid,1,range(1,13)),(f-f.mean())/np.ptp(f),rcond=None)[0]
    return [(d,b),(m[0],c)]
def compare(v):
    R,d,b=ephem(v)
    models=profiles(v)
    g=compress(v)
    parts=[]
    for t,n,f,Z,s,k in g:
        terms=[]
        for j,(params,coeff) in enumerate(models):
            X=basis(ph(t,R,params),1,np.arange(1,len(coeff)//2+1))@coeff
            den=(X@(n*X)-(Z@X)@(Z@X))/s**2
            num=(X@f)/s**2
            terms.extend([num,den])
        parts.append((v,k,min(t),max(t),*terms))
    df=pd.DataFrame(parts,columns='target sector t0 t1 nq dq nl dl'.split())
    for name in ['q','l']:
        n=df['n'+name];d=df['d'+name]
        beta=np.maximum(0,(n.sum()-n)/(d.sum()-d))
        df['gain'+name]=2*beta*n-beta**2*d
    df['advantage']=df.gainq-df.gainl
    df['late']=df.t0>R.end
    print(v,len(df),sum(df.advantage>0),sum(df.late),sum(df.late&(df.advantage>0)),df.gainq.sum(),df.gainl.sum(),flush=True)
    return df
if __name__=='__main__':
    df=pd.concat([compare(v)for v in focus[:3]])
    df.to_csv('predictions.csv',index=False,float_format='%.10g')
