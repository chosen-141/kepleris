"""Isolate the changing secondary, compare epoch fits and evaluate ranking by region."""
from orbit14013 import *
from figures import *
def secondary():
    a=pd.read_csv('orbit14013.csv')
    t,y,s,h=data()
    R=catalog().loc[NAME]
    phase=delta((t-R.E)/R.P)
    out=[]
    for _,r in a[a.omit==-2].iterrows():
        z=r['a b e_or_q0 omega_or_slope U sigma1 sigma2 depth1 depth2 baseline3 baseline4'.split()].values.astype(float)
        model={'parallel':'fixed','two_lines':'linear'}.get(r.label,'orbit')
        b=profiles(t,z,model,3 if r.label=='cubic_shape' else 2,r.label!='fixed_width')
        for key,j in [('late',(t>=9000)&(h==1)),('V',h==2)]:
            m=j&(abs(phase)>.14)
            vals=test(a=np.vstack([t[m],y[m],s[m],h[m]]),z=z,model=model,k=3 if r.label=='cubic_shape' else 2,velocity=r.label!='fixed_width')
            out.append(dict(model=r.label,group=key,n=m.sum(),large=sum(b[m]>.06),rms=vals[0],scaled=vals[1],rho=vals[2],scale=vals[3]))
    d=pd.DataFrame(out)
    d.to_csv('outside14013.csv',index=False,float_format='%.9g')
    print(d.round(4).to_string(index=False))
def chart():
    fig,(a,b)=plt.subplots(1,2,figsize=(9.6,3.6),layout='constrained')
    u=pd.read_csv('curves14013.csv')
    d=pd.read_csv('sparse_times.csv');d=d[(d.name==NAME)&(d.k==2)&d.good]
    a.axvspan(9000,12500,color='#edf2f6')
    for label,tag,c in [('eccentric','Early fit',teal),('two_lines','Two lines',grey)]:
        m=u[u.model==label]
        a.plot(m.t,m.gap,'-'if label=='eccentric'else'--',lw=1.7,color=c,label=tag)
    a.errorbar(d.t,d.sep,yerr=d.se,fmt='o',ms=5,color=navy,capsize=3,label='I timing')
    r=pd.read_csv('orbit14013.csv').query("omit==-1 and label=='eccentric'").iloc[0]
    t=np.linspace(2100,12500,450)
    z=r['a b e_or_q0 omega_or_slope U'.split()].to_numpy(float)
    p,_=centers(t,z,'orbit')
    a.plot(t,p[:,1]-p[:,0],':',lw=1.6,color=rust,label='All I fit')
    w=pd.read_csv('sparse_stress.csv').query('name==@NAME and k==2 and block=="late"').iloc[0]
    a.plot(w.t,w.sep,'D',color=rust,ms=5,mfc='white',label='Thin late fold')
    a.set(xlim=(1900,12500),ylim=(.17,.72),xlabel='HJD − 2450000',ylabel='Gap (cycles)')
    a.set_title('A    OGLE-LMC-ECL-14013')
    a.legend(fontsize=7.6,frameon=False,ncol=1,loc='upper right')
    g=pd.read_csv('holdout14013.csv')
    b.plot([-.02,.30],[-.02,.30],'--',c=grey,lw=1.1)
    for group,c,title in [('V',teal,'V · 125 points'),('late',rust,'Late I · 85 points')]:
        f=g[g.group==group]
        b.errorbar(f.prediction*100,f.observed*100,yerr=100*f.scatter/np.sqrt(f.n),color=c,fmt='o',ms=5,capsize=3,label=title)
    b.lines[0].set_data([0,28],[0,28])
    b.set(xlabel='Predicted flux loss (%)',ylabel='Mean measured loss (%)')
    b.set_title('B    Measurements outside the fit')
    b.legend(frameon=False,loc='upper left')
    finish(fig,'rapid')
def ranking():
    q=pd.concat([pd.read_csv(f)for f in Path('atlas').glob('test*.csv')]).dropna(subset=['late'])
    q['offset']=abs(q.early-.5)
    q['positive']=abs(q.late-q.early)>=.020
    q['region']=q.groupby([q.name.str[5:8],np.floor(q.ra*.7),np.floor(q.dec*2)]).ngroup()
    rng=np.random.default_rng(1771)
    # Resample entire cells keeping the score threshold fixed at its observed value.
    d=[];h=int(np.ceil(len(q)/10))
    fig,(a,b)=plt.subplots(1,2,figsize=(9.5,3.45),layout='constrained')
    a.plot([0,100],[0,100],':',c=grey)
    for key,label,c in [('score','Six features',teal),('offset','Eclipse offset',rust)]:
        t=q.sort_values([key,'name'],ascending=[False,True])
        a.plot(np.arange(1,len(t)+1)*100/len(t),t.positive.cumsum()*100/t.positive.sum(),label=label,c=c,lw=1.9)
        a.scatter([h*100/len(t)],[t.positive.iloc[:h].sum()*100/t.positive.sum()],color=c,s=30,zorder=3)
        u=t.iloc[:h].groupby('region').positive.agg(['size','sum']).reindex(range(q.region.nunique()),fill_value=0)
        j=rng.integers(0,len(u),size=(8192,len(u)))
        pp=u['sum'].values[j].sum(1)/u['size'].values[j].sum(1)
        d.append(dict(method=key,cut=t[key].iloc[h-1],regions=len(u),precision=t.positive.iloc[:h].mean(),lo=np.quantile(pp,.025),hi=np.quantile(pp,.975)))
    pd.DataFrame(d).to_csv('regional.csv',index=False,float_format='%.9g')
    a.set(xlabel='Targets inspected (%)',ylabel='Large changes recovered (%)')
    a.set_title('A    Ranking 4,953 other systems');a.legend(frameon=False,loc='lower right')
    w=pd.read_csv('directions.csv')
    for i,(key,label,c) in enumerate([('small','Smaller contrast',grey),('large','At least 4%',teal)]):
        g=w[(w.from_epoch=='sep3')&(w['sample'].isin(['all','LMC','SMC']))&(w.width=='w')&(w.cut==key)]
        b.errorbar(np.arange(3)+(i-.5)*.18,g.fraction*100,yerr=np.array([g.fraction-g.lo,g.hi-g.fraction])*100,fmt='o',ms=6,color=c,capsize=3,label=label)
    b.axhline(50,c=grey,ls=':');b.set_xticks(range(3),['Both','LMC','SMC']);b.set_ylim(45,76)
    b.set_title('B    Direction from widths alone');b.set_ylabel('Correct sign (%)')
    b.legend(frameon=False,ncol=2,fontsize=8.3,loc='upper center');finish(fig,'ranking')
if __name__=='__main__':secondary();chart();ranking()
