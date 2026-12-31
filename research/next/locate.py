"""Joint difference photometry, all sectors aligned to celestial east and north."""
from project import *
from scipy.optimize import least_squares
def extract_maps(n):
    out=[]
    for f in sorted(V.glob(n+'-s*.fits')):
        s=int(f.stem.split('-s')[1])
        if (n,s) not in approved():continue
        t,Y,sig,M,Z,x,y=prep(f)
        with fits.open(f)as h,warnings.catch_warnings():
            warnings.simplefilter('ignore')
            ra,dec=h[0].header['RA_OBJ'],h[0].header['DEC_OBJ']
            ra1,dec1=WCS(h[2].header).all_pix2world(*np.indices((9,9)).reshape(2,-1)[::-1],0)
            dx=(ra1-ra)*np.cos(np.radians(dec))*3600
            dy=(dec1-dec)*3600
        h,l,r=model(n,t)
        X=remove(Z,np.exp(-.5*(delta(h,0.)/l)**2))
        C=np.linalg.inv(X.T@X)
        amps=C@(X.T@M)
        out.append((s,dx,dy,amps,1/(np.diag(C)*sig[0]**2)))
    return out
def analyze(n,items):
    S,x,y,a,w=map(np.array,zip(*items))
    def solve(i,use,maxr=55,fix=0):
        good=(x*x+y*y<maxr**2)&use[:,None]
        index=np.where(good)[0];X=x[good];Y=y[good];F=a[:,i][good];W=w[index,i]**.5
        # jointly estimate constant background, depth and a circular profile
        def residual(z):
            u,v,d,off,h=z
            return W*(F-off-d*np.exp(-.5*((X-u)**2+(Y-v)**2)/(h if not fix else fix)**2))
        return least_squares(residual,[0,0,.8,0,14],bounds=([-33,-33,0,-2,7],[33,33,20,2,22]),max_nfev=60).x
    for i in range(a.shape[1]):
        z=solve(i,S>0)
        q=np.array([solve(i,S!=s) for s in S])
        se=q.std(axis=0)*(len(S)-1)**.5
        a1=solve(i,S>0,40,13)
        yield [n,i,len(S),*z,*se[:2],*a1[:2],*solve(i,S<=39)[:2],*solve(i,S>39)[:2]]
if __name__=='__main__':
    rows=[]
    for n in names:
        cache=V/(n+'maps.npy')
        if not cache.exists():
            items=extract_maps(n)
            np.save(cache,np.array(items,dtype=object))
        items=np.load(cache,allow_pickle=True)
        rows.extend(analyze(n,items))
        d=pd.DataFrame(rows,columns='name arm sectors east north peak base width jack_e jack_n small_e small_n early_e early_n late_e late_n'.split())
        d.to_csv('positions.csv',index=False,float_format='%.6g')
        print(d[d.name==n].round(2).to_string(index=False),flush=True)
