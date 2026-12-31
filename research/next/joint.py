"""Joint timing proxies. Compare inclinations, eclipse shapes and correlated survey offsets."""
from project import *
import sys
sys.path.insert(0,'../priority')
from diagnose import gap
from scipy.optimize import least_squares
def clocks(n,k):
    if n=='L07352':
        u=pd.read_csv(B/f'turn{k}.csv')
        u=u[(u.name==code(n))&u.good&~u.block.str.contains('V')]
        return u.t.to_numpy(),u.sep.to_numpy(),u.se.to_numpy()
    a=pd.read_csv('../priority/points.csv')
    a=a[(a.name==code(n))&(a.k==k)&a.good&~a.block.str.contains('V')]
    return a.t.to_numpy(),a.observed.to_numpy(),np.sqrt(np.maximum(0,a.sigma.to_numpy()**2-.003**2))
def fit(n,k,inc,shift,mode,width,ap,omit=-1,fix=None):
    t,y,e=clocks(n,k)
    n1=len(t)
    if mode=='joint':
        g=pd.read_csv('grid.csv')
        a=g[(g.name==n)&(g.ap==ap)&(g.width==width)]
        assert len(a)==3 and n in ['S04686','L07352','L14013']
        t=np.r_[t,a.time];y=np.r_[y,a.gap];e=np.r_[e,np.maximum(.002,(a.p84-a.p16)/2)]
    use=np.arange(len(t))!=omit
    mask=np.arange(len(t))>=n1
    def model(z,time):
        return gap(time,6000,z[0],z[1],fix or z[2],inc)
    def res(z):
        return np.r_[((model(z,t)+mask*z[3]-y)/np.hypot(.003,e))[use],z[3]/shift]
    init={'L07352':[.061,185,15],'S04686':[.125,328,46],'L14013':[.31,110,53]}[n]
    a=least_squares(res,init+[0.],bounds=([.001,init[1]-135,9,-.1],[.68,init[1]+135,180,.1]),ftol=1.e-9)
    z=a.x;cov=np.linalg.pinv(a.jac.T@a.jac)
    return [n,k,inc,shift,mode,width,ap,omit,fix or 0.,len(t[use]),z[0],z[1],fix or z[2],np.sqrt(max(0,cov[2,2])),z[3],2*a.cost,*model(z,np.arange(11000,13200,700))]
if __name__=='__main__':
    rows=[]
    for n,i,U in [('S04686',79,29.8),('L14013',81.27,40.1),('L07352',90,None)]:
        base=(n,2,i,.003,'joint',.024,0)
        for k in [2,3]:
            for inc in [i,90 if i!=90 else 78]:
                for shift in [.003,.01]:
                    for w,j in [(.024,0),(.019,0),(.032,0),(.024,1),(.024,2),(.024,3)]:
                        rows.append(fit(n,k,inc,shift,'joint',w,j))
        if U:rows.append(fit(*base,fix=U))
        for j in range(len(clocks(n,2)[0])+3):rows.append(fit(*base,omit=j))
        rows.append(fit(n,2,i,.003,'ogle',.024,0))
    d=pd.DataFrame(rows,columns='name k i bias_scale mode width ap omit fixed n e omega6000 U local_scale bias chi2 gap11000 gap11700 gap12400 gap13100'.split())
    d.to_csv('joint.csv',index=False,float_format='%.8g')
    print(d[((d.k==2)&(d.width==.024)&(d.ap==0)&(d.omit<0)&(d.bias_scale==.003))].round(5).to_string(index=False))
    print(d[(d.fixed==0)&(d['mode']=='joint')].groupby('name').U.agg(['min','max']))
