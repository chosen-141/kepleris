"""Fit all four minima simultaneously in flux. Test simple temporal cancellation of delays."""
from drift import *
def model(label,obs,k=2,ell=True):
    t,y,s=obs;R=catalog().loc[NAME]
    T=pd.read_csv('secondaries.csv').set_index('name').loc[NAME]
    a=(t-R.E)/R.P;b=(t-T.ref)/T.trialP
    F=10**(-.4*(y-np.median(y)))-1.
    s=s*(F+1.)
    w0=1/np.hypot(s,np.median(s))
    w0=w0/np.median(w0);w=w0
    L=np.column_stack([np.ones(len(t)),np.cos(a*4*np.pi),np.cos(b*4*np.pi)])
    if not ell:L=L[:,:1]
    ph=np.column_stack((a,a,b,b))
    def cost(z):
        h=abs(delta(ph,z[:4])/z[4:8])
        return w*(F+np.exp(-.5*h**k)@z[8:12]-L@z[12:])
    m=L.shape[1]
    lo=np.r_[[-.055,.43,-.07,.355],np.full(4,.010),np.zeros(4),np.full(m,-.065)]
    hi=np.r_[[.065,.57,.07,.64],np.full(4,.080),np.full(4,.3),np.full(m,.065)]
    for i in range(3):
        if i==0:
            starts=[np.r_[[.005,.50,0,q],np.full(4,.031),[.11,.055,.10,.08],np.zeros(m)]for q in [.426,.485,.54]]
        else:starts=[z]
        opt=min([least_squares(cost,x,bounds=(lo,hi),max_nfev=80)for x in starts],key=lambda r:r.cost)
        z=opt.x
        r=opt.fun/w
        if i<2:w=w0*np.sqrt(np.minimum(1.,3*max(.006,np.median(abs(r))*1.4826)/np.maximum(abs(r),1.e-8)))
    j=np.unique(np.floor(t/15),return_inverse=True)[1]
    V=np.linalg.pinv(opt.jac.T@opt.jac)
    err=V@np.array([np.bincount(j,h*opt.fun)for h in opt.jac.T])
    row=dict(block=label,n=len(t),t=t.mean(),k=k,ell=int(ell),bound=sum(abs(opt.active_mask)))
    for l,h,P in [('A',0,R.P),('B',2,T.trialP)]:
        for c,v in [('sep',np.array([-1,1])),('mid',np.array([.5,.5])*P)]:
            row[l+c]=z[h:h+2]@v-(.25*P if c=='mid' else 0)
            row[l+c+'err']=np.linalg.norm(v@err[h:h+2])
    return row
def run():
    rows=[]
    for k,ell in [(2,True),(2,False),(3,True)]:
        for label,d in intervals():
            if label=='V':continue
            rows.append(model(label,d,k,ell))
    a=pd.DataFrame(rows)
    a.to_csv('fourdips.csv',index=False,float_format='%.9g')
    print(a[['block','k','ell','bound','Asep','Aseperr','Bsep','Amid','Amiderr','Bmid','Bmiderr']].round(4).to_string(index=False))
if __name__=='__main__':run()
