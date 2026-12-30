"""Release forecasts on all 68 fitted signals and plot timings and tests."""
from figures import *
import json
def layers():
    fit=pd.read_csv('turnfit.csv')
    a=pd.concat([pd.read_csv('atlas/changing%d.csv'%i)for i in [1,2]]).set_index('name')
    base=fit[(fit.k==2)&(fit.floor==.003)&fit.U.notna()].set_index('name')
    alt=fit[(fit.k==3)&(fit.floor==.003)].set_index('name')
    widths=pd.read_csv('durations.csv').query('k==2').set_index('name')
    v=pd.read_csv('vwidth.csv').set_index('name')
    m=base.join(a[['ra','dec','old','P','E','note']]).join(alt.U.rename('altU')).join(widths[['width_esin','depth_esin']]).join(v.slope.rename('v_width'))
    return m.sort_values('U'),pd.read_csv('turn2.csv')
def val(r,t):
    phase=(np.asarray(t)-6400)*2*np.pi/(365.25*r.U)
    return .5+r.ec*np.cos(phase)+r.es*np.sin(phase)
def release():
    a,y=layers()
    d=[]
    for n,r in a.iterrows():
        x=y[y.name==n]
        times=[11000,11700,12400,13200]
        d.append(dict(name=n,**r.to_dict(),**{'phase'+str(t):val(r,t)for t in times},survey='OGLE III/IV',classification='selected eclipse timing reversal',start_center=x.t.min(),end_center=x.t.max(),evidence='turn2.csv',alternate='Profile evolution or blended light',test='Time both eclipses and compare widths'))
    a=pd.DataFrame(d)
    a.to_csv('rotations.csv',index=False,float_format='%.9g')
    a.to_json('rotations.json',orient='records',indent=1,double_precision=9)
    print(len(a),a.nV.sum(),(a.vabs<a.vline).sum(),a.vabs.median(),a.vline.median())
def gallery():
    a,y=layers()
    fig,axes=plt.subplots(2,2,figsize=(9.4,4.7),layout='constrained')
    for ax,k in zip(axes.ravel(),['LMC-07352','LMC-17433','SMC-01086','LMC-20608']):
        n='OGLE-'+k[:3]+'-ECL-'+k[-5:]
        r=a.loc[n];x=y[(y.name==n)&y.good]
        u=np.linspace(2050,12500,450)
        ax.axvspan(10456,12600,color='#ebf1f5');ax.axhline(.5,color='#9cb1c0')
        ax.plot(u,val(r,u),lw=1.65,color=teal)
        for j,label,color,marker in [('3I','III · I',navy,'o'),('4I','IV · I',navy,'o'),('4V','IV · V',rust,'D')]:
            b=x[x.block.str.startswith(j)]
            ax.errorbar(b.t,b.sep,yerr=b.se,color=color,marker=marker,linestyle='',ms=4.8,mew=.6,mfc='white' if j=='3I' else color,capsize=2,label=label,zorder=3)
        ax.set_title(k+'     /     '+('%.2f'%r.U)+' yr trial')
        ax.set_xlim(1950,12500);ax.set_xticks([2500,5000,7500,10000,12500]);ax.margins(y=.14)
    for ax in axes[1]:ax.set_xlabel('HJD − 2450000')
    for ax in axes[:,0]:ax.set_ylabel('Gap (cycles)')
    handles,labs=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labs,loc='outside upper center',ncol=3,frameon=False)
    finish(fig,'turns')
def checks():
    a=pd.read_csv('shear.csv')
    co=pd.Series({n:np.polyfit(b.esin,b.adjusted,1)[0] for n,b in a.groupby('name')})
    fake=pd.Series({n:np.polyfit(b.esin,b.fixed,1)[0] for n,b in a.groupby('name')})
    v=pd.read_csv('vwidth.csv')
    fig,axes=plt.subplots(1,2,figsize=(9.6,3.5),layout='constrained')
    ax,b=axes
    g=pd.read_csv('scores.csv')
    for i,(color,method,label) in enumerate([(navy,'constant','Fixed'),(teal,'half','Half rate'),(rust,'unit','Full rate')]):
        w=g[g.model==method]
        ax.bar(np.arange(3)+(i-1)*.24,w['mean'],color=color,width=.22,label=label)
    ax.set_xticks(np.arange(3),['Both','LMC','SMC'])
    ax.set_title('A    Forecast errors on 532 binaries')
    ax.set_ylabel('Mean absolute error (cycles)');ax.set_ylim(0,.065)
    ax.legend(loc='upper left',frameon=False,ncol=3,fontsize=8)
    for i,(lab,arr,col) in enumerate([('Simulation',fake,grey),('I band',co,teal),('V band',v.slope,rust)]):
        b.scatter(np.sort(arr),(np.arange(len(arr))+.5)/len(arr),s=16,c=col,alpha=.85,label=lab)
    b.axvline(0,color=navy,lw=.9)
    b.set_xlabel('Response of relative width to predicted e sin ω')
    b.set_title('B    Eclipse widths track timing')
    b.set_ylabel('Cumulative fraction')
    b.legend(loc='lower right',frameon=False,fontsize=8);b.set_xlim(-1.5,3.8)
    finish(fig,'testing')
if __name__=='__main__':release();gallery();checks()
