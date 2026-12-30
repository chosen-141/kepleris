"""Figures for the release, driven by the published tables."""
import matplotlib.pyplot as plt
import matplotlib.ticker as mt
from matplotlib.lines import Line2D
from pathlib import Path
import pandas as pd,numpy as np
import os
navy='#19324a';teal='#007c78';rust='#b84524';grey='#526979';gold='#a36b15'
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'KeplerisClocks','font.size':9.3,
 'text.color':navy,'axes.labelcolor':navy,'axes.titlecolor':navy,'axes.edgecolor':'#aec0cb','axes.spines.right':False,'axes.spines.top':False,
 'xtick.color':grey,'ytick.color':grey,'axes.titleweight':'bold','axes.titlelocation':'left',
 'axes.titlesize':11,'axes.titlepad':10,'axes.grid':True,'grid.color':'#e2ebef','grid.linewidth':.7,'axes.axisbelow':True})
def finish(fig,name):
    fig.savefig(name+'.svg',metadata={'Date':None},bbox_inches='tight',pad_inches=.13)
    if 'A' in os.environ:fig.savefig(Path(os.environ['A'])/(name+'.png'),dpi=110,bbox_inches='tight',pad_inches=.13)
    plt.close(fig)
def drifts():
    fig,(a,b)=plt.subplots(1,2,figsize=(9.6,3.6),gridspec_kw={'width_ratios':[1.08,1]},layout='constrained')
    data=pd.read_csv('drift_shapes.csv');fits=pd.read_csv('drift.csv')
    for i,(k,title,c) in enumerate(zip(['III','early','late2'],['OGLE-III','Early IV','Final IV'],[navy,teal,rust])):
        f=fits[fits.block==k].iloc[0];q=data[data.block==k].dropna()
        x=np.linspace(.30,.66,240)
        y=-f.depth_q*np.exp(-.5*((x-f.q)/f.sigma_q)**2)
        a.plot(x,100*y-13*i,c=c,lw=1.8)
        a.scatter(q.phase,100*q.residual-13*i,c=c,s=13,edgecolors='white',linewidths=.38,zorder=5)
        a.text(.68,-13*i-3.4,title,ha='right',color=c,weight='bold',size=9)
    a.set(xlim=(.3,.69),ylim=(-38,5),xlabel='Phase at 1.369465 days',ylabel='Relative flux (%) + vertical offset')
    a.set_title('A    The second dip arrives earlier')
    q=pd.read_csv('chunks.csv')
    z=pd.read_csv('trials.csv');z=z[np.isclose(z.floor,.004)]
    f=z[z.model=='cosine'].sort_values('chi').iloc[0];l=z[z.model=='line'].iloc[0]
    t=np.linspace(2300,12600);u=(t-7000)/365.25
    b.plot(t,.5+l.x0+l.x1*u,'--',color=grey,lw=1.5,label='Linear')
    b.plot(t,.5+np.cos(2*np.pi*u/f.trial)*f.x0+np.sin(2*np.pi*u/f.trial)*f.x1,color=teal,lw=1.9,label='Illustrative cosine')
    b.axhline(.5,color=grey,ls=':',lw=.9)
    b.axvspan(10457,12750,color='#edf3f6')
    b.errorbar(q['mean'],q.sep,yerr=np.hypot(q.se,.004),fmt='o',markersize=5,color=navy,mec='white',mew=.6,elinewidth=1,capsize=2)
    b.set(xlim=(2000,12750),ylim=(.33,.60),xlabel='HJD − 2450000',ylabel='Separation (orbital cycles)')
    b.text(11600,.577,'Projection',ha='center',size=8,color=grey)
    b.set_title('B    Eleven separate timing fits');b.legend(frameon=False,loc='lower left',fontsize=8)
    finish(fig,'moving')
def pair():
    fig,axes=plt.subplots(2,2,figsize=(9.6,4.4),layout='constrained')
    q=pd.read_csv('profiles.csv');s=pd.read_csv('secondaries.csv').set_index('name')
    for ax,n in zip(axes.ravel(),['ELL-03995','ECL-04559','ECL-15866','ECL-06746']):
        k='OGLE-LMC-'+n
        r=q[q.name==k]
        x=((r.phase+.2)%1)-.2;j=np.argsort(x.values)
        ax.plot(x.iloc[j],r.early.iloc[j]*1000,c=teal,lw=1.7,label='Early template')
        ax.scatter(x,r.late*1000,s=14,facecolor=rust,edgecolors='white',linewidths=.3,zorder=4,label='Late residuals')
        ax.set_title('LMC-'+n+'    /    %.6f d'%s.loc[k].trialP)
        ax.set_xlim(-.21,.81);ax.invert_yaxis()
    for ax in axes[1]:ax.set_xlabel('Phase on secondary clock')
    for ax in axes[:,0]:ax.set_ylabel('Residual (mmag)')
    axes[0,0].legend(loc='lower right',frameon=False,fontsize=8)
    finish(fig,'predict')
def clocks():
    fig,axes=plt.subplots(1,2,figsize=(9.6,3.6),layout='constrained')
    a,b=axes
    r=pd.read_csv('periods.csv');r=r[r.target=='S09446']
    e=pd.read_csv('earliest.csv').query('band=="Idia" and nh==6').iloc[0]
    m=pd.read_csv('../magellanic/clock.csv').iloc[0]
    def period(x):return 1/(1/m.P+(m.d1+2*m.d2*(x-7700)/2556.75)/2556.75)
    u=np.linspace(600,10500)
    a.plot(u,period(u),ls='--',color=grey,lw=1.3)
    a.plot(u[u>5300],period(u[u>5300]),c=teal,lw=2.3)
    a.errorbar(r['mean'],r.period,xerr=np.array([r['mean']-r.start,r.end-r['mean']]),yerr=r.se,fmt='o',color=teal,ms=5)
    a.scatter(e['mean'],e.period,c=rust,s=36,zorder=4)
    a.annotate('OGLE-II   73.644 d',xy=(e['mean'],e.period),xytext=(950,73.06),arrowprops={'arrowstyle':'-','color':rust},color=rust)
    a.text(4150,73.52,'Backward projection',color=grey,size=8.3)
    a.set(xlabel='HJD − 2450000',ylabel='Photometric period (days)',xlim=(300,11000),ylim=(71.34,74.08))
    a.set_title('A    SMC-09446 over 27 years')
    t=pd.read_csv('minima.csv').query('target=="L45447" and pcs==5');z=pd.read_csv('tesstiming.csv').query('target=="L45447" and pcs==5 and model=="all"').iloc[0]
    x=np.linspace(8250,11050);xx=(x-9500)/2556.75
    b.plot(x,z.phase0+z.phase1*xx+z.phase2*xx**2,color=teal,lw=1.9,label='Curved phase')
    b.plot(x,np.polyval(np.polyfit(t.t,t['shift'],1),x),ls='--',c=grey,label='Straight phase')
    b.scatter(t.t,t['shift'],s=18,c=np.where(t.t>10457,rust,navy),edgecolors='white',linewidths=.6,zorder=4)
    b.set(xlabel='Approximate HJD − 2450000',ylabel='Phase shift from catalogue period',xlim=(8150,11130))
    b.set_title('B    LMC-45447 in 43 TESS sectors');b.legend(loc='upper left',frameon=False)
    finish(fig,'baselines')
def mass():
    g=pd.read_csv('population.csv').dropna(subset=['worst']).nlargest(8,'worst').sort_values('worst')
    fig,ax=plt.subplots(figsize=(9.6,3.55),layout='constrained');j=np.arange(len(g))
    ax.set_xscale('log')
    ax.hlines(j,g.worst,g.nominal12,color='#b4c9cc',lw=2)
    ax.scatter(g.nominal12,j,s=42,color='white',edgecolor=navy,lw=1.2,label='Nominal markers',zorder=3)
    ax.scatter(g.worst,j,s=29,color=teal,label='Combined sensitivity test',zorder=4)
    ax.set_yticks(j,g.name.str.replace('OGLE-',''))
    ax.set(xlim=(.5,900000),xlabel='Minimum companion mass required for a pure delay (solar masses)')
    ax.set_title('Most restrictive tests among 65 usable clocks')
    ax.legend(loc='lower right',frameon=False)
    finish(fig,'travel')
if __name__=='__main__':clocks();mass();drifts();pair()
