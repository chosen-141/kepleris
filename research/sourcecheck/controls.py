"""Run independent timing-window deletion, projection, and conditional controls."""
from analysis import *
from scipy.optimize import minimize_scalar
def transfer():
    # For sensitivity avoid all overlap in time. Refit OGLE frequency including both eras.
    src=list(ogle('1749'))
    late=max(max(read('1749',b)[0])for b in ['g','bp','rp'])
    keep=[t>late if j==4 else np.ones(len(t),bool) for j,t,_,_ in src]
    def train(g):
        seq=[];cost=0.
        for (_,t,y,s),sel in zip(src,keep):
            t=t[sel];s=s[sel];y=y[sel]
            X=np.column_stack([np.ones(len(y)),design(t,F,8),design(t,g/2,4)])
            w=1/np.hypot(s,.004)
            b=np.linalg.lstsq(w[:,None]*X,w*y,rcond=None)[0]
            cost+=np.sum((w*(y-X@b))**2)
            seq.append((t.mean(),b))
        return cost,seq
    g=minimize_scalar(lambda z:train(z)[0],method='bounded',bounds=(2.12635,2.12647),options={'xatol':1.e-11}).x
    (t1,b1),(t2,b2)=train(g)[1]
    records=[]
    for b in ['g','bp','rp']:
        t,y,e=read('1749',b)
        h=(t-t1)/(t2-t1)
        u=design(t,F,8)
        p=(1-h)*(u@b1[1:17])+h*(u@b2[1:17])
        v=design(t,g/2,4)
        z=(b1[-8:]+b2[-8:])/2
        s=v[:,[1,5]]@z[[1,5]]
        w=v[:,[0,4]]@z[[0,4]]
        for k,cols in [('primary',[p]),('whole',[p+s+w]),('split',[p,s,w])]:
            records.append([b,k,g,late,sum(keep[0]),sum(keep[1]),sum(~keep[1]),*calc(t,y,cols)])
    d=pd.DataFrame(records,columns='band model freq cutoff n3 n4 removed n blocks raw_rms rms cv_rms scale se score'.split())
    d.to_csv('disjoint.csv',index=False,float_format='%.10g')
    print(d.round(5).to_string(index=False),flush=True)
def run():
    d=pd.read_csv('gaia_prediction.csv')
    res=[];stats=[];med=[]
    rng=np.random.default_rng(17495881)
    for b,u in d.groupby('band'):
        t,y,p,s,w=u[['time','loss','orbital','strong','weak']].values.T
        j=np.unique(np.floor(t/4),return_inverse=True)[1]
        combined=s+w
        X=np.column_stack([np.ones(len(y)),p])
        Q=np.linalg.qr(X)[0]
        y0=y-Q@(Q.T@y)
        a0=combined-Q@(Q.T@combined)
        beta=a0@y0/(a0@a0)
        separ=np.linalg.lstsq(np.column_stack([X,s,w]),y,rcond=None)[0]
        half=y-X@separ[:2]-separ[2]*s
        for k,h in enumerate(t):
            res.append([b,h,((h-8000)*G)%1,((h-8000)*G/2)%1,y0[k],a0[k],a0[k]*beta,half[k],w[k],separ[3]*w[k],u.error.values[k]])
        for f,target,extra in [(G,s,[w]),(G/2,w,[s])]:
            for model,z in [('primary',np.column_stack([X,*extra])),('flex',np.column_stack([X,*extra,design(t,F,2)]))]:
                q=np.linalg.qr(z)[0]
                def project(x):return x-q@(q.T@x)
                a=project(y);v=project(target);v/=np.linalg.norm(v)
                observed=a@v/np.linalg.norm(a)
                flips=rng.choice([-1.,1.],size=(50000,max(j)+1))
                # Refold residuals using random signs within independent 4-day blocks.
                exceed=0
                for sample in np.array_split(flips,25):
                    x=project((a*sample[:,j]).T)
                    scores=v@x/np.linalg.norm(x,axis=0)
                    exceed+=int(np.sum(scores>=observed))
                # Random control frequencies with free phase, same data and primary basis.
                ratios=[]
                for i in range(25):
                    ff=rng.uniform(.3,5,1000)
                    ph=2*np.pi*(t[:,None]-8000)*ff
                    c=project(np.cos(ph));sine=project(np.sin(ph))
                    c/=np.linalg.norm(c,axis=0)
                    sine-=c*(c*sine).sum(0)
                    sine/=np.linalg.norm(sine,axis=0)
                    ratios.extend(np.hypot(a@c,a@sine)/np.linalg.norm(a))
                # Fold at requested period, fitting phase as well.
                q2=np.linalg.qr(project(design(t,f,1)))[0]
                rho=np.linalg.norm(a@q2)/np.linalg.norm(a)
                stats.append([b,f,model,observed,exceed,len(flips),rho,sum(np.array(ratios)>=rho),len(ratios),np.quantile(ratios,.99)])
    pd.DataFrame(res,columns='band time phase_strong phase_weak residual prediction scaled residual_weak weak weak_scaled error'.split()).to_csv('residual.csv',index=False,float_format='%.10g')
    tab=pd.DataFrame(stats,columns='band frequency model corr sign_exceed flips phase_free freq_exceed draws freq_q99'.split())
    tab.to_csv('controls.csv',index=False,float_format='%.9g')
    print(tab.round(4).to_string(index=False),flush=True)
if __name__=='__main__':run();transfer()
