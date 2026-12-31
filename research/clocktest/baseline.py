"""Recover seasonal MACHO delays, triangulate orbital scale and test repeatability."""
from backwards import *
from scipy.stats import pearsonr
def run(manifest='vault.csv',output='historical.csv'):
    a=pd.read_csv('cloud_models.csv')
    g=pd.read_csv('cloud_shifts.csv').query('half==-1')
    rows=[];fitrows=[]
    for n in targets():
        t,m,e,w=get(n)
        r=catalog().loc[n]
        z=a[a.name==n]
        b=z[z.model=='line'].iloc[0]
        h=z[z.model=='cycle'].iloc[0]
        c=h[['const','slope','cos','sin']].values.astype(float)
        T=h['T']
        v=template(((t-r.E)/r.P-design(t,T)@c)%1,light(m),w,8)
        for band,x,y,s in external(n,manifest):
            if band not in ['red','blue','Idia']:continue
            j=(s>0)&(s<.15)&np.isfinite(x+y+s)
            if not sum(j):continue
            j&=abs(y-np.median(y[j]))<1.
            x,y,s=x[j],light(y[j]),s[j]
            p=((x-r.E)/r.P)%1
            a0=np.floor((x-100)/365.25)
            for k in sorted(set(a0)):
                j=a0==k
                if j.sum()<18:continue
                shift,amp,sc,se=measure(p[j],y[j],s[j],np.ones(sum(j)),v,.18)
                if amp<.2 or amp>3 or se>.04 or abs(shift)>.17:continue
                pred=design(x[j],T)@c
                line=design(x[j],0)@np.array([b.const,b.slope])
                rows.append([n,band,k,j.sum(),x[j].mean(),shift,se,pred.mean(),line.mean(),amp])
        q=g[g.name==n]
        for label,sample in [('all',q),('III',q[q.day<5200]),('IV',q[q.day>=5200])]:
            if len(sample)<6:continue
            x,y,s=[sample[col].values for col in ('day','phase','err')]
            f=lambda L:np.sum(fit(x,y,s,L)[1]**2/(s*s+.0008**2+np.median(s)**2))
            grid=np.linspace(.72*T,1.28*T,151)
            j=np.argmin([f(i)for i in grid])
            new=minimize_scalar(f,bounds=(grid[max(0,j-1)],grid[min(150,j+1)]),method='bounded').x
            beta,res=fit(x,y,s,new)
            A=np.linalg.norm(beta[2:])*r.P*86400
            F=(A/499.004784)**3/(new/365.25)**2
            K=2*np.pi*299792.458*A/(new*86400)
            fitrows.append([n,label,len(sample),x.min(),x.max(),new,A,F,K,np.median(abs(res))*r.P*86400])
    u=pd.DataFrame(rows,columns='name band k n day observed err pred line scale'.split())
    u.to_csv(output,index=False,float_format='%.9g')
    h=pd.DataFrame(fitrows,columns='name source n start end period delay f_mass K_kms mae'.split())
    if manifest=='vault.csv':h.to_csv('physics.csv',index=False,float_format='%.9g')
    print(h[h.name.str.endswith(('20642','05057','02828'))].round(2).to_string(index=False))
    for n,d in u.groupby('name'):
        k=d.groupby('k')[['observed','pred','line']].mean()
        if len(k)<3:continue
        x,y,z=k.values.T
        print(n,len(k),round(np.corrcoef(x,y)[0,1],3),sum(abs(x-y)<abs(x-z)),round(np.median(abs(x-y))/np.median(abs(x-z)),3))
if __name__=='__main__':run()
