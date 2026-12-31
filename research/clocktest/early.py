"""Measure time shifts using only OGLE-III I as shape reference, then forecast OGLE-IV I."""
from backwards import external,light,targets,catalog,series,measure,template,np,pd
from robustness import scan

def clean(t,y,s):
    j=(s>0)&(s<.15)&np.isfinite(t+y+s)
    j&=abs(y-np.median(y[j]))<1.
    return t[j],light(y[j]),s[j]

def run():
    stats=[];epochs=[];coeff=[]
    for n in targets():
        r=catalog().loc[n]
        def phase(t):return ((t-r.E)/r.P)%1
        t,y,s=clean(*series(n,'3I'))
        early=[('III',t,y,s)]
        early.extend((b,*clean(x,u,e)) for b,x,u,e in external(n) if b in ['red','blue'])
        for order in (4,6,8):
            v=template(phase(t),y,1/(1+(s/np.median(s))**2),order)
            def shifts(sample):
                out=[]
                for band,x,u,e in sample:
                    groups=np.floor((x-100)/(182.625 if band in ['III','IV'] else 365.25))
                    for k in np.unique(groups):
                        j=groups==k
                        if sum(j)<13:continue
                        h,amp,sc,se=measure(phase(x[j]),u[j],e[j],np.ones(sum(j)),v,.18)
                        if .2<amp<3 and se<.04 and abs(h)<.17:
                            out.append([band,k,x[j].mean(),h,se])
                return pd.DataFrame(out,columns='band k day h se'.split())
            a=shifts(early)
            a=a.groupby([a.band=='III','k'])[['day','h','se']].mean()
            tt,g,e=a.values.T
            if len(g)<8:continue
            basis,fit,D=scan(tt,g,e,1,False)
            freq,c=fit(g[:,None])
            w=1/np.hypot(e,np.median(e))
            def polynomial(q):
                func=lambda x:np.vander((x-6500)/3652.5,q+1,increasing=True)
                beta=np.linalg.lstsq(func(tt)*w[:,None],w*g,rcond=None)[0]
                return lambda x:func(x)@beta
            models=[polynomial(1),polynomial(2),lambda x:basis(x,freq)[0]@c[0]]
            coeff.append([n,order,len(g),1/freq[0],*c[0]])
            # No OGLE IV flux enters the reference template or ephemerides above.
            x,u,err=clean(*series(n,'4I'))
            b=shifts([('IV',x,u,err)])
            obs=b.h.values
            cut=b.day.values
            scale=r.P*86400
            yhat=np.column_stack([m(cut)for m in models])
            loss=abs((obs[:,None]-yhat+.5)%1-.5)*scale
            for i,row in enumerate(b.itertuples()):
                epochs.append([n,order,row.day,row.h*scale,row.se*scale,*yhat[i]*scale])
            corr=[]
            for m in models:
                mod=np.interp((phase(x)-m(x))%1,np.arange(4097)/4096,v)
                corr.append(np.corrcoef(mod,u)[0,1])
            stats.append([n,order,1/freq[0],len(x),len(b),*np.median(loss,axis=0),sum(loss[:,2]<loss[:,:2].min(axis=1)),*corr])
    for name,z,cols in [('early_coeff',coeff,'name order n period const slope cos sin'),('early_epochs',epochs,'name order day seconds se line quad cycle'),('early_test',stats,'name order period points bins line quad cycle wins r_line r_quad r_cycle')]:
        a=pd.DataFrame(z,columns=cols.split())
        a.to_csv(name+'.csv',index=False,float_format='%.10g')
        if name=='early_test':print(a.round(5).to_string(index=False))
if __name__=='__main__':run()
