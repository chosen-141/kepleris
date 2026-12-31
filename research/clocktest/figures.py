"""Rebuild figures from released tables with no archive downloads."""
import plots
from plots import panels,save,green,rust,blue,navy,plt,np,pd,os,Path
plots.W=Path(os.environ.get('X','/tmp'))
def load(k):return pd.read_csv(k+'.csv')
def period():
    a,b=panels()
    g=load('period_change');g=g[g.K==5].sort_values('change')
    x=np.arange(len(g))
    a.set_title('31 binaries with two period estimates')
    a.scatter(x,g.expected,c=rust,s=18,label='Historical model')
    a.errorbar(x,g.change,g.error,fmt='o',ms=4,capsize=1.6,lw=1,color=green,label='OGLE measurements')
    a.axhline(0,lw=1,color=navy);a.set(xlabel='Rank by observed change',ylabel='Period change (seconds)')
    a.legend(fontsize=8.5,loc='upper left')
    h=load('periods');h=h[(h.K==5)&h.name.str.endswith('218952')]
    b.set_title('BLG-218952 changes direction')
    b.errorbar(h.day,h.delta,h.se,fmt='o-',color=green,capsize=3,label='Four independent fits')
    u=g[g.name.str.endswith('218952')].iloc[0]
    b.plot([u.day2,u.day3],[u.mid_model,u.late_model],'s--',color=rust,label='2024 model')
    b.set(xlabel='HJD − 2450000 (days)',ylabel='Period relative to reference (s)')
    b.legend(fontsize=8.5,loc='lower left')
    save('period')
def resid():
    a,b=panels();d=load('merger_full')
    for ax,n in [(a,'218952'),(b,'314826')]:
        ax.set_title('OGLE-BLG-ECL-'+n)
        q=d[d.name.str.endswith(n)]
        ax.axhline(0,color=rust,lw=1.5,label='2024 model')
        ax.axvspan(9600,10970,color='#eaf3f1')
        ax.errorbar(q.day,q.residual/60,q.err/60,color=green,fmt='o-',ms=4,capsize=2,label='OGLE I')
        k=load('satellite_phase');k=k[(k.aperture==0)&(k.length==2)&k.name.str.endswith(n)]
        ax.errorbar(k.day,k.measured/60,k.jack/60,fmt='s',ms=4,capsize=2,color=blue,label='TESS')
        ax.set(xlabel='HJD or approx. BJD − 2450000',ylabel='Minutes late')
        ax.legend(fontsize=8.5,loc='upper left')
    save('arrivals')
def group():
    a,b=panels()
    d=load('stress')
    a.set_title('32 potential merger systems')
    for i,k in enumerate(['early','mid','late']):
        q=d[k].values/60
        a.scatter(i+np.linspace(-.18,.18,len(q)),np.sort(q),color=green,s=15)
        a.plot([i-.27,i+.27],[np.median(q)]*2,color=rust,lw=2)
    a.axhline(0,lw=1,color=navy);a.set_xticks([0,1,2],['Before 7400','7400–8800','From 9600'])
    a.set(xlabel='HJD − 2450000',ylabel='Per-star median delay (min)')
    b.set_title('Artificial shifts in real sampling')
    s=load('recovery')
    labels=[]
    for i,(k,g)in enumerate(s.groupby('injected')):
        b.scatter(i+np.linspace(-.17,.17,len(g)),sorted(g.bias+k),s=16,c=green)
        b.plot([i-.26,i+.26],[k,k],color=rust,lw=2)
        labels.append(str(int(k)))
    b.set_xticks(range(4),labels)
    b.set(xlabel='Injected shift (seconds)',ylabel='Median recovered shift (s)')
    save('group')
def older():
    a,b=panels()
    d=load('ensemble')
    a.set_title('Prediction success by interval')
    for i,l in enumerate(['A','B']):
        g=d[(d.panel==l)&(d.metric!='rms_')]
        v=g.fraction.values*100
        a.bar(np.arange(3)+i*.36-.18,v,.34,color=[green,blue][i],label='List '+l)
        for j,y in enumerate(v):a.text(j+i*.36-.18,y+2,'%.0f%%'%y,ha='center',fontsize=9)
    a.set_xticks(range(3),['Early fit','Middle','Late'])
    a.set(ylabel='Better than linear (%)',ylim=(0,115))
    a.legend(loc='lower left',ncol=2,facecolor='white',frameon=True,fontsize=8)
    d=load('paired');d=d[d.day>5200]
    b.set_title('BLG-200302 exceeds the expected range')
    b.plot(d.day,d.model,color=rust,lw=2,label='Published light-time term')
    b.errorbar(d.day,d.observed,d.error,fmt='o-',ms=4,color=green,label='Average of eclipses')
    b.set(ylabel='Delay (seconds)',xlabel='HJD − 2450000')
    b.legend(fontsize=8.5,loc='upper left')
    save('published')
def clouds():
    d=load('cloud_shifts');g=load('cloud_models')
    for ax,n in zip(panels(),['20642','02828']):
        r=g[(g.model=='cycle')&g.name.str.endswith(n)].iloc[0]
        t=np.linspace(1800,10600,400)
        x=2*np.pi*(t-6500)/r['T']
        y=r.const+r.slope*(t-6500)/3652.5+r.cos*np.cos(x)+r.sin*np.sin(x)
        ax.plot(t,y*r.P*1440,color=navy,label='Circular fit')
        for h,c in [(0,green),(1,rust)]:
            u=d[(d.name==r['name'])&(d.half==h)]
            ax.scatter(u.day,u.phase*r.P*1440,s=12,color=c,label=['First half','Second half'][h])
        ax.set(title=r['name'],ylabel='Measured delay (min)',xlabel='HJD − 2450000')
        ax.legend(loc='lower center',ncol=3,fontsize=8,bbox_to_anchor=(.5,1.14))
    save('clouds')
def audit():
    a,b=panels();d=load('cycle_audit')
    for ax,k,j in [(a,'before','Printed integer cycles'),(b,'after','Two half-cycle adjustments')]:
        ax.set_title(j)
        ax.scatter(d.t,d[k]/(3600 if k=='before' else 1),s=23,c=[rust]*2+[green]*(len(d)-2))
        ax.axhline(0,color=navy,lw=1)
        ax.set(xlabel='HJD − 2450000',ylabel='Discrepancy ('+('hours' if k=='before' else 'seconds')+')')
    save('audit')
if __name__=='__main__':period();resid();group();older();clouds();audit()
def long_series():
    d=load('cloud_shifts');g=load('cloud_models')
    old=load('historical')
    for ax,n in zip(panels(),['20642','05057']):
        r=g[(g.model=='cycle')&g.name.str.endswith(n)].iloc[0]
        t=np.linspace(-1300,11100,600)
        x=2*np.pi*(t-6500)/r['T']
        y=r.const+r.slope*(t-6500)/3652.5+r.cos*np.cos(x)+r.sin*np.sin(x)
        ax.plot(t,y*r.P*1440,color=navy,lw=1.4,label='OGLE fit')
        u=d[(d.name==r['name'])&(d.half==-1)]
        ax.scatter(u.day,u.phase*r.P*1440,s=16,color=green,label='OGLE I')
        m=old[old.name==r['name']].groupby('k')[['day','observed']].mean()
        ax.scatter(m.day,m.observed*r.P*1440,s=21,color=rust,label='MACHO')
        ax.set(title=r['name'],ylabel='Measured delay (min)',xlabel='HJD − 2450000')
        ax.legend(loc='lower center',ncol=3,fontsize=8,bbox_to_anchor=(.5,1.14))
    save('decades')
    for start in (0,5):
        f,axs=plt.subplots(3,2,figsize=(10,6),layout='constrained')
        for (_,r),ax in zip(g[g.model=='cycle'].iloc[start:start+5].iterrows(),axs.ravel()):
            t=np.linspace(2100,10600,400)
            x=2*np.pi*(t-6500)/r['T']
            y=r.const+r.slope*(t-6500)/3652.5+r.cos*np.cos(x)+r.sin*np.sin(x)
            ax.plot(t,y*r.P*1440,color=navy,lw=1.4)
            u=d[(d.name==r['name'])&(d.half==-1)]
            ax.scatter(u.day,u.phase*r.P*1440,s=12,color=green)
            ax.set_title(r['name']+'    /    %.0f d'%r['T'],fontsize=10)
            ax.set_ylabel('Minutes',fontsize=9);ax.tick_params(labelsize=8)
        f.supxlabel('HJD − 2450000, OGLE I photometry')
        axs.ravel()[-1].set_axis_off()
        save('gallery' if start==0 else 'gallery2')
if __name__=='__main__':long_series()
