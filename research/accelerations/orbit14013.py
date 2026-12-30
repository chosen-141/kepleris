"""Direct edge-on eccentric timing model for a sparse-test lead. Photometric proxy only."""
from refit import *
NAME='OGLE-LMC-ECL-14013'
def data():
    a=[]
    for i,k in enumerate(['3I','4I','4V']):
        t,m,s=series(NAME,k)
        f=1-10**(-.4*(m-np.median(m)))
        a.append(np.column_stack([t,f,s*(1-f),np.zeros(len(t))+i]))
    return np.vstack(a).T
def centers(t,z,model):
    x=(t-6000)/365.25
    b0,b1,e,w,U=z[:5]
    if model=='orbit':
        om=w+2*np.pi*x/U
        f=np.pi/2-om[:,None]+np.array([0.,np.pi])
        E=np.arctan2(np.sqrt(1-e**2)*np.sin(f),e+np.cos(f))
        c=delta((E-e*np.sin(E)-f)/(2*np.pi))
        v=1+(e*np.sin(om))[:,None]*np.array([1.,-1.])
        return (b0+b1*x)[:,None]+[0.,.5]+c,v
    p=b0+b1*x;q=e+w*x
    return np.column_stack([p,q]),np.ones((len(t),2))
def profiles(t,z,model,k,velocity):
    R=catalog().loc[NAME]
    center,v=centers(t,z,model)
    phase=((t-R.E)/R.P)[:,None]
    X=np.exp(-.5*abs(delta(phase-center)*(v if velocity else 1)/z[5:7])**k)
    return X@z[7:9]
def solve(data,model='orbit',k=2,velocity=True,init=None):
    t,y,s,h=data
    a=pd.read_csv('sparse_times.csv')
    d=a[(a.name==NAME)&a.good&(a.k==2)&~a.block.str.startswith('4V')]
    x=(d.t.values-6000)/365.25
    c,b=np.polyfit(x,(d.p+d.q-.5)/2,1)
    if model=='orbit':
        low=[-.2,-.04,.01,.02,20];high=[.2,.04,.72,3.5,240]
        seeds=[[b,c,e,1.75,U]for e,U in [(.25,55),(.33,70),(.42,90),(.52,120)]]
    else:
        pp,qq=np.polyfit(x,d.p,1),np.polyfit(x,d.q,1)
        if model=='fixed':pp[0]=qq[0]=np.average([pp[0],qq[0]])
        seeds=[[pp[1],pp[0],qq[1],qq[0],1]]
        low=[-.2,-.04,.2,-.04,0];high=[.2,.04,.8,.04,2]
    low=np.r_[low,.008,.008,.04,.025,-.1,-.1];high=np.r_[high,.08,.08,.6,.4,.1,.1]
    w=1/np.hypot(.012,s)
    def adjust(z):
        if model=='fixed':z=z.copy();z[3]=z[1]
        return z
    def cost(z):
        z=adjust(z)
        return w*(profiles(t,z,model,k,velocity)+np.where(h==0,z[9],z[10])-y)
    steps=[np.r_[p,.022,.024,.27,.13,0.,0.]for p in seeds]if init is None else [init]
    options=[least_squares(cost,s0,bounds=(low,high),loss='soft_l1',f_scale=2,ftol=1e-9,max_nfev=150,x_scale='jac')for s0 in steps]
    q=min(options,key=lambda o:o.cost)
    return adjust(q.x),q
def test(a,z,model,k,velocity):
    t,y,s,h=a
    p=profiles(t,z,model,k,velocity)
    D=y-y.mean();F=p-p.mean()
    scale=max(0,D@F/(F@F))
    return np.sqrt(np.mean((D-F)**2)),np.sqrt(np.mean((D-scale*F)**2)),np.corrcoef(y,p)[0,1],scale
def run():
    a=data();t,y,s,h=a;train=(t<9000)&(h<2);late=(t>=9000)&(h<2);V=h==2
    print('counts',sum(train),sum(late),sum(V),flush=True)
    rows=[];traces=[];points=[]
    for label,model,k,v in [('eccentric','orbit',2,True),('cubic_shape','orbit',3,True),('fixed_width','orbit',2,False),('two_lines','linear',2,False),('parallel','fixed',2,False)]:
        z,q=solve(a[:,train],model,k,v)
        for omit in [-2,-1]+(list(np.unique((t[train]//550).astype(int))) if label=='eccentric' else []):
            sel=train if omit==-2 else (h<2) if omit==-1 else train&((t//550)!=omit)
            r,m=(z,q) if omit==-2 else solve(a[:,sel],model,k,v,init=z)
            entry=dict(label=label,omit=omit,n=sum(sel),cost=m.cost,success=m.success,bound=sum(abs(m.active_mask)),**dict(zip('a b e_or_q0 omega_or_slope U sigma1 sigma2 depth1 depth2 baseline3 baseline4'.split(),r)))
            for name,d in [('train',train),('late',late),('V',V)]:
                for key,value in zip(('rms','scaled','cor','scale'),test(a[:,d],r,model,k,v)):entry[name+'_'+key]=value
            for epoch in [10110,11000,11700,12400,13200]:
                p,u=centers(np.array([epoch]),r,model);entry['gap'+str(epoch)]=p[0,1]-p[0,0]
            rows.append(entry)
            if omit==-2:
                print(label,np.round(r[:9],6),round(q.cost,2),round(entry['late_rms'],4),round(entry['V_rms'],4),round(entry['late_cor'],4),flush=True)
                g=np.arange(2100.,13251.,60.)
                u,speed=centers(g,z,model)
                for tt,(p1,p2)in zip(g,u):traces.append(dict(model=label,t=tt,p=p1,q=p2,gap=p2-p1))
                pred=profiles(t,z,model,k,v)
                for tag,d in [('late',late),('V',V)]:
                    if label=='eccentric':
                        points.extend([dict(group=tag,t=tt,relative_loss=obs,prediction=calc)for tt,obs,calc in zip(t[d],y[d],pred[d])])
    pd.DataFrame(rows).to_csv('orbit14013.csv',index=False,float_format='%.10g')
    pd.DataFrame(traces).to_csv('curves14013.csv',index=False,float_format='%.8g')
    # Only binned residual comparisons are published.
    a=pd.DataFrame(points)
    a['bin']=pd.cut(a.prediction,[-1,.005,.03,.07,.14,.21,1],labels=False)
    a.groupby(['group','bin']).agg(n=('t','size'),prediction=('prediction','mean'),observed=('relative_loss','mean'),scatter=('relative_loss','std')).to_csv('holdout14013.csv',float_format='%.8g')
if __name__=='__main__':run()
