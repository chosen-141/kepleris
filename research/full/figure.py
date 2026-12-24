"""Render the quantitative follow-up panels without network or FITS input."""
from pathlib import Path
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np,pandas as pd
out=Path(__file__).parent
mpl.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a9b8c6','xtick.color':'#465a70','ytick.color':'#465a70','text.color':'#0e2e4b','axes.labelcolor':'#234565','svg.fonttype':'none','svg.hashsalt':'kepleris2'})
ink='#113e61'; teal='#008679'; rust='#c45429'
def plot(ax,title):
    ax.grid(axis='y',lw=.65,color='#dfe6ec')
    ax.set_axisbelow(True)
    ax.set_title(title,loc='left',fontweight='bold',fontsize=12,pad=12)
def save(fig,name):
    fig.savefig(out/(name+'.svg'),bbox_inches='tight',facecolor='white',metadata={'Date':None})
    plt.close(fig)
fig,ax=plt.subplots(3,1,figsize=(9.1,9.6),layout='constrained')
d=pd.read_csv(out/'projection.csv').query('flux=="PDC"').sort_values('q')
for h,col in enumerate(['c2','s2']):
    a=ax[h]
    plot(a,('A    Cosine' if h==0 else 'B    Sine')+' at twice the orbital frequency')
    for mod,c,ls,name in [('orbital',rust,'--','Orbit only'),('orbital+free',teal,'-','Orbit + nearby frequency')]:
        z=d[d.model==mod]
        a.plot(z.q,z['pred_'+col],color=c,ls=ls,lw=2,label=name)
    a.scatter(z.q,z[col],s=34,c=ink,zorder=4,label='Measured in Kepler')
    a.axvline(9.5,color='#8096a5',lw=1,ls=':')
    a.set(xticks=range(1,18),xlabel='Quarter',ylabel='Coefficient (ppm)')
    if h==0:a.legend(frameon=False,ncol=3,fontsize=9,loc='lower left',bbox_to_anchor=(0,-.49))
a=ax[2]
plot(a,'C    Two nights disagree near the same orbital phase')
v=pd.read_csv(out/'nightly.csv')
phase=((v.JD_minus2454833-133.50348)/5.546083089)%1
grid=np.linspace(0,1,300)
a.plot(grid,-49.990237-.499665*np.sin(2*np.pi*grid),color=teal,lw=2,label='Symmetric error fit')
a.plot(grid,-49.990237-6.34766*np.sin(2*np.pi*grid),color=rust,ls='--',lw=1.6,label='If the sine term were all beaming')
a.errorbar(phase,v.rv,yerr=v.error,fmt='o',color=ink,ms=5,capsize=3,lw=1,label='Nightly CAFE measurements')
for i in [0,1]:a.annotate('Night '+str(v.night.iloc[i]),(phase.iloc[i],v.rv.iloc[i]),xytext=(10,1 if i==0 else -13),textcoords='offset points',fontsize=9)
a.set(xlim=(-.02,1.02),xlabel='Orbital phase from transit',ylabel='Radial velocity (km/s)')
a.legend(loc='lower center',ncol=3,fontsize=8.5,frameon=False,bbox_to_anchor=(.5,-.47))
save(fig,'beat')
fig,ax=plt.subplots(2,1,figsize=(9,6.6),layout='constrained')
a=ax[0]; plot(a,'A    One timing fit per observing segment')
v=pd.read_csv(out/'timings.csv').query('duration==2.56 and order==2')
for key,col,name in [('K',ink,'Kepler'),('T',rust,'TESS')]:
    r=v[v.mission==key]
    a.scatter(r.cycle,r.oc_min,c=col,s=30,label=name,zorder=3)
b=pd.read_csv(out/'ephemeris.csv').query('hours==2.56 and baseline_order==2 and sample=="both"').iloc[0]
g=np.linspace(0,1020)
a.plot(g,(b.bkjd-133.50348+(b.period-5.546083089)*g)*1440,c=teal,label='Joint linear fit')
a.set(xlabel='Cycle from the Kepler reference transit',ylabel='Offset (minutes)')
a.legend(ncol=3,frameon=False,loc='upper left',fontsize=9)
a=ax[1];plot(a,'B    Residual dips overlap the inverted controls')
z=pd.read_csv(out/'peaks.csv')
for j,c,name in [(1,ink,'Dips'),(-1,rust,'Inverted')]:
    x=np.sort(z[z.sign==j].ratio)
    a.step(x,np.arange(len(x),0,-1),where='post',c=c,label=name,lw=1.8)
a.set(yscale='log',xlabel='Mean event depth divided by its standard error',ylabel='Fits at or above score')
a.legend(frameon=False,loc='lower left')
save(fig,'timing')
fig,ax=plt.subplots(2,1,figsize=(9,6.9),layout='constrained')
match=pd.read_csv(out/'neighbours.csv')
a=ax[0];plot(a,'A    Triggers sharing a nearby binary’s period and eclipse time')
has=match.disposition.notna()
a.hist([match[has].arcsec,match[~has].arcsec],bins=np.arange(0,61,4),stacked=True,color=[ink,rust],label=['False-positive KOI match','No same-period KOI match'])
a.set(xlabel='Separation (arcseconds)',ylabel='Trigger–binary pairs')
a.legend(frameon=False)
a=ax[1];plot(a,'B    Where did the light disappear?')
pairs=pd.read_csv(out/'pair_pixels.csv').query('cut==0.001')
for j,(key,r) in enumerate(pairs.groupby('target')):
    for shift,st,col,label in [(0,True,ink,'Target stamp'),(.17,False,teal,'Binary stamp')]:
        g=r[(r.target==r.stamp)==st]
        ratio=g.to_target_px/(g.to_target_px+g.to_eb_px)
        a.scatter(ratio,j+shift+np.linspace(-.065,.065,len(g)),s=42,c=col,edgecolors='white',lw=.65,label=label if j==0 else None,zorder=4)
a.axvline(.5,color=rust,ls='--',lw=1)
a.set(xlim=(-.03,1.03),yticks=np.arange(4)+.08,yticklabels=['KIC '+str(k) for k in sorted(pairs.target.unique())],xticks=[0,.25,.5,.75,1],xticklabels=['Target','0.25','Equal distance','0.75','Binary'],xlabel='Distance to target divided by the sum of both distances')
a.legend(frameon=False,loc='upper left')
save(fig,'matches')
