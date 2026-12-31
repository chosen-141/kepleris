"""Publication figures and sampled model curves for the interactive archive."""
import matplotlib.pyplot as plt, numpy as np, pandas as pd
from matplotlib.lines import Line2D
from audit import table as rd
from pathlib import Path
import os,sys
sys.path.insert(0,'../priority')
from diagnose import gap
navy='#173347';blue='#245f9e';red='#bb472a';green='#008579';grey='#68808a'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':'#b6ccd1','xtick.color':navy,'ytick.color':navy,'svg.fonttype':'none','svg.hashsalt':'Kepleris','axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlecolor':navy})
def save(fig,n):
    fig.savefig(n+'.svg',metadata={'Date':None})
    p=Path(n+'.svg');p.write_text('\n'.join(l.rstrip() for l in p.read_text().splitlines())+'\n')
    if 'V'in os.environ:fig.savefig(Path(os.environ['V'])/(n+'.png'),dpi=210)
    plt.close(fig)
def style(ax):
    ax.grid(axis='y',color='#dce7eb',lw=.7);ax.set_axisbelow(True)
    ax.tick_params(length=3)
d=rd('track')
def curves(n,t):
    if 'GD-' in n:
        a=rd('gdjoint');b=a[(a.name==n)&(a.k==2)&(a.floor==.0015)&~a.omit]
        if not len(b):return []
        r=b.iloc[0];q=2*np.pi*(t-8000)/365.25/r.best
        return [(r.best,.5+r.ec*np.cos(q)+r.es*np.sin(q))]
    if 'BLG' in n:
        a=rd('blgmodel')
        b=a[(a.tag==int(n[-6:]))&(a['mode']=='prior')]
    else:
        a=rd('disks');b=a[(a.name==n[5]+n[-5:])&(a.stage=='early')]
    return [(r.U,gap(t,6000,r.e,np.degrees(r.w),r.U,r.i))for r in b.itertuples()]
def points(ax,n):
    for kind,m,c in [('OGLE','o',blue),('TESS','D',red)]:
        a=d[(d.name==n)&(d.survey==kind)]
        ax.errorbar(a.t,100*a.gap,100*a.error,fmt=m,color=c,ms=6.8,mec='white',mew=.8,elinewidth=1.35,zorder=5)
def plot():
    fig,axes=plt.subplots(1,2,figsize=(11,4.9))
    fig.subplots_adjust(top=.74,bottom=.21,left=.073,right=.972,wspace=.20)
    fig.text(.072,.9,'When does the second eclipse arrive?',fontsize=19,weight='bold')
    for ax,n,title,limit in zip(axes,['OGLE-BLG-ECL-116892','OGLE-SMC-ECL-04686'],['Bulge 116892','Small Magellanic Cloud 04686'],[8400,9000]):
        t=np.linspace(2200,11300,300);style(ax)
        ax.axvspan(limit,11300,color='#edf3f6')
        ax.axhline(50,color=grey,lw=1,linestyle=':')
        for j,(u,v) in enumerate(curves(n,t)):
            ax.plot(t,v*100,color=grey if j else green,lw=2,ls='--' if j else '-')
        ax.set_xlim(2200,11300);ax.set_xticks([3000,5000,7000,9000,11000])
        ax.set_title(title,loc='left',fontsize=12,pad=10)
        points(ax,n)
    axes[0].set_ylabel('Eclipse gap (% of orbit)')
    fig.text(.075,.831,'Shading marks dates after the OGLE training cut. Error bars show local timing precision.',fontsize=10.5)
    fig.text(.52,.105,'Julian date minus 2,450,000',ha='center')
    fig.legend([Line2D([],[],color=c,marker=m,ls=ls,lw=2)for c,m,ls in [(blue,'o','none'),(red,'D','none'),(green,None,'-'),(grey,None,'--')]],['OGLE','TESS','Period fitted to early data','29.8 years fixed, other parameters refitted'],ncol=4,frameon=False,loc='lower center',bbox_to_anchor=(.5,-.006))
    save(fig,'prediction')
    fig,axes=plt.subplots(2,2,figsize=(10.6,6.2))
    fig.subplots_adjust(hspace=.46,wspace=.21,top=.79,bottom=.13,left=.088,right=.965)
    fig.text(.085,.915,'Four changing eclipse gaps',fontsize=18,weight='bold')
    fig.text(.086,.858,'Blue circles show OGLE. Orange diamonds show TESS. Curves are trial descriptions of the data.')
    for ax,tag in zip(axes.flat,['LMC-ECL-07352','LMC-ECL-14013','GD-ECL-004850','GD-ECL-005577']):
        n='OGLE-'+tag;t=np.linspace(2400 if tag[0]=='L'else 3650,11200,300);style(ax)
        u,v=curves(n,t)[0]
        ax.plot(t,v*100,color=green,lw=1.7)
        points(ax,n)
        ax.set_title(tag.replace('-ECL-',' ')+'   /   '+('early geometry' if tag[0]=='L'else 'gap fit'),loc='left',fontsize=11)
        ax.set_xticks([4000,6000,8000,10000])
    fig.text(.019,.47,'Eclipse gap (% of orbit)',rotation=90,va='center');fig.text(.5,.033,'Julian date minus 2,450,000',ha='center')
    save(fig,'turns')
    fig,axes=plt.subplots(2,2,figsize=(10.6,5.9));fig.subplots_adjust(hspace=.42,wspace=.2,top=.78,bottom=.14,left=.1,right=.96)
    fig.text(.092,.91,'Two periods in the same field',fontsize=18,weight='bold')
    fig.text(.093,.848,'Orbital phase repeats from 0 to 1. The other signal has been subtracted. Dip depth increases downward.')
    h=rd('profiles');c=rd('clocks')
    for i,tag in enumerate(['000259','001749']):
        for j in [0,1]:
            ax=axes[i,j];style(ax)
            u=h[h.name.str.endswith(tag)&(h.arm==j)]
            v=c[c.name.str.endswith(tag)].iloc[0]
            P=2/v.g if j else 1/v.f
            for ins,color in [('s',red),('I',blue)]:
                q=u[u.kind==ins]
                ax.plot(q.phase,q.loss,'-'if ins=='s'else 'o',color=color,lw=1.9,ms=2.7,alpha=.9)
            ax.invert_yaxis()
            ax.set_title('GD '+tag+'   /   '+('additional fold' if j else 'catalogue')+f'   /   {P:.6f} d',loc='left',fontsize=10.5)
    fig.text(.03,.47,'Loss / harmonic amplitude',rotation=90,va='center')
    fig.text(.5,.037,'Phase from day 8,000    •    OGLE points in blue    •    TESS curve in orange',ha='center')
    save(fig,'two')
if __name__=='__main__':plot()
