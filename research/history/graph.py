"""Historical gaps in the context of OGLE-only orbital curves."""
import sys
sys.path.insert(0,'../priority')
from diagnose import gap,np,pd
import matplotlib.pyplot as plt
from pathlib import Path
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'archive','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#a4b3b9','text.color':'#153949'})
a=pd.read_csv('gaps.csv')
d=pd.read_csv('../next/disks.csv')
obs=pd.read_csv('../next/track.csv')
fig,axes=plt.subplots(1,2,figsize=(11.8,5.45))
fig.subplots_adjust(top=.76,bottom=.22,wspace=.21,left=.075,right=.965)
fig.text(.062,.89,'Testing orbital models with older measurements',fontsize=19,weight='bold')
for ax,n,title in zip(axes,['L07352','S02454'],['LMC 07352  /  Two cycles','SMC 02454  /  A remaining mismatch']):
    ax.set_title(title,loc='left',weight='bold')
    ax.set_xlabel('Day (HJD − 2,450,000, approximate)')
    ax.grid(axis='y',color='#dde5e8')
    for r in d[(d.name==n)&(d.stage=='all')&(d.variant=='default')].itertuples():
        t=np.arange(-1200 if n=='L07352'else 400,11010,15)
        ax.plot(t,100*gap(t,6000,r.e,np.degrees(r.w),r.U,r.i),c='#be4e29' if r.fixed else '#00796f',lw=1.9,ls='--'if r.fixed else'-',label=f'{r.U:.2f} yr')
    for field,m,c in [('OGLE','o','#173d66'),('TESS','D','#ba4b12')]:
        z=obs[obs.name.str.endswith(n[1:])&(obs.survey==field)]
        if len(z):ax.errorbar(z.t,100*z.gap,100*z.error,fmt=m,c=c,ms=5,mec='white',mew=.6,label=field)
    for kind,lab,m,c in [('MACHO_R','MACHO red','s','#bb343a'),('MACHO_B','MACHO blue','^','#2f8cc5'),('OGLE2_Idia','OGLE-II','s','#ad3978')]:
        z=a[(a.target==n)&(a.form==2)&(a.band==kind)&(a.part!=0 if n=='L07352' else a.part==0)]
        if len(z):ax.errorbar(z.day,100*z.measured,100*z.local_error,fmt=m,c=c,ms=7,mec='white',mew=.7,label=lab)
    ax.legend(loc='lower center',ncol=3 if n=='L07352' else 2,fontsize=8.4,frameon=False)
    ax.set_ylim((43,55)if n=='L07352'else(37,54))
axes[0].set_ylabel('Eclipse separation (% of orbit)')
fig.text(.07,.063,'The older measurements were excluded from both geometric fits. Markers average observing windows. Bars show local timing errors.',fontsize=9)
fig.savefig('historical.svg',metadata={'Date':None})
p=Path('historical.svg')
p.write_text('\n'.join(s.rstrip()for s in p.read_text().splitlines())+'\n')
