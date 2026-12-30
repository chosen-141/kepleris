"""Independent archival comparison with published OGLE-II secondary phases."""
from atlas import *
def compare():
    old=pd.read_csv('legacy.csv').set_index('name')
    a=old[old.same&old.trial1050.notna()].sort_index()
    r,u=layers();r=r.loc[a.index]
    u=u[u.good&~u.block.str.startswith('4V')]
    f=u.sort_values('t').drop_duplicates('name').set_index('name').loc[a.index]
    b=abs(a.gap_old.to_numpy()-.5)
    first=abs(f.sep.to_numpy()-.5)
    view=[]
    for t in [700,900,1050,1200,1400]:
        raw=val(r,t).to_numpy();prior=abs(raw-.5)
        err=abs(prior-b)
        view.append(dict(epoch=t,n=len(r),mean=err.mean(),median=np.median(err),maxerr=max(err),within=sum(err<=.01),signed_within=sum(abs(raw-a.gap_old.to_numpy())<=.01),rho=np.corrcoef(b,prior)[0,1],first_mae=np.mean(abs(b-first)),beats_first=sum(err<abs(b-first)),fixed_mae=b.mean()))
    v=pd.DataFrame(view)
    x=a.trial1050.to_numpy();s=abs(x-.5)
    rng=np.random.default_rng(482676)
    g=np.repeat(b[None,:],100000,axis=0)
    for k in ('LMC','SMC'):
        j=a.index.str[5:8]==k;g[:,j]=rng.permuted(g[:,j],axis=1)
    score=abs(g-s).mean(axis=1)
    v['extreme1050']=sum(score<=abs(b-s).mean()+1.e-12);v['permutations']=len(g)
    v.to_csv('backwards.csv',index=False,float_format='%.9g')
    print(v.round(5).to_string(index=False))
    fig,(ax,h)=plt.subplots(1,2,figsize=(9.6,3.7),layout='constrained')
    for z in (ax,h):z.plot([-.10,.1],[-.10,.1],ls='--',c=grey,lw=1)
    for tag,c,m in [('LMC',teal,'o'),('SMC',rust,'D')]:
        j=a.index.str[5:8]==tag
        ax.scatter(x[j]-.5,a.gap_old.values[j]-.5,color=c,edgecolor='white',linewidth=.6,s=38,marker=m,label=tag,zorder=3)
        h.scatter(s[j],b[j],color=c,edgecolor='white',linewidth=.6,s=38,marker=m,zorder=3)
    ax.set(xlim=(-.078,.078),ylim=(-.078,.078),xlabel='Predicted offset (cycles)',ylabel='OGLE-II offset (cycles)')
    h.set(xlim=(-.004,.078),ylim=(-.004,.078),xlabel='Predicted absolute offset (cycles)',ylabel='OGLE-II absolute offset (cycles)')
    ax.set_title('A    Signed phase minus 0.5')
    h.set_title('B    Independent of eclipse labels')
    ax.legend(loc='lower right',frameon=False)
    finish(fig,'backwards')
if __name__=='__main__':compare()
