"""Figures from the frozen measurements. PNG copies go only to the working cache."""
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from pathlib import Path
import pandas as pd,numpy as np,os
from glob import glob
W=Path(os.environ['W'])
navy='#13314a';green='#087e79';rust='#c45628';blue='#3269aa'
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'kepleris','font.size':10,'text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy,'axes.edgecolor':'#b1c0c9','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.titleweight':'bold','axes.titlelocation':'left','legend.frameon':False})
def panels():
    f,axs=plt.subplots(1,2,figsize=(9.6,3.45),layout='constrained')
    for ax in axs:
        ax.grid(axis='y',color='#dbe5eb',lw=.65);ax.set_axisbelow(True);ax.tick_params(axis='both',length=0,pad=6)
        ax.yaxis.set_major_locator(MaxNLocator(6))
    return axs
def save(name):
    p=Path(name+'.svg')
    plt.savefig(p,metadata={'Date':None})
    p.write_text('\n'.join(x.rstrip()for x in p.read_text().splitlines())+'\n')
    plt.savefig(W/(name+'.png'),dpi=205)
    plt.close()
def timing():
    b=pd.read_csv('../ephemerides/predictions.csv')
    for ax,n in zip(panels(),['TrES-2 b','HAT-P-7 b']):
        d=b[(b.name==n)&(b.variant=='pdc')].sort_values('bkjd')
        ax.set_title(n)
        ax.axhline(0,color=navy,lw=1.3,label='Constant period')
        ax.plot(d.bkjd,d.prediction,color=rust,lw=2,label='Proposed decay' if n=='TrES-2 b' else 'Velocity prediction')
        ax.errorbar(d.bkjd,d.offset,d.error,fmt='o',ms=5,capsize=2,color=green,mec='white',mew=.55,label='TESS')
        ax.set_xlabel('BJD − 2454833 (days)');ax.set_ylabel('Delay (seconds)')
        ax.set_ylim((-108,100) if n=='TrES-2 b' else (-45,455))
        ax.legend(loc='upper left',fontsize=8,ncol=2)
    save('timing')
def waves():
    d=pd.concat(pd.read_csv(p)for p in glob('season_*.csv'))
    for i,(ax,n,P) in enumerate(zip(panels(),['194940','280041'],[.4654535,.3709233])):
        a=d[(d.name.str.endswith(n))&(d.era!='4V')]
        ax.set_title('OGLE-BLG-ECL-'+n)
        f=pd.read_csv('forecast'+str(i)+'.csv').query('degree==1 and eccentric and day<=10600')
        ax.plot(f.day,f.delay*P*1440,color=navy,lw=1.6)
        for era,col in zip(['2I','3I','4I'],[rust,blue,green]):
            g=a[a.era==era]
            ax.errorbar(g.day,g.delay*P*1440,g.error*P*1440,fmt='o',label='OGLE '+{'2I':'II','3I':'III','4I':'IV'}[era],ms=5.7,color=col,mec='white',mew=.6)
        ax.set_xlabel('HJD − 2450000 (days)');ax.set_ylabel('Timing shift (minutes)')
        ax.set_ylim(-24,47);ax.legend(fontsize=8,ncol=3,loc='upper left')
    save('waves')
def colour():
    a=pd.read_csv('../sourcecheck/residual.csv')
    for ax,b,c in zip(panels(),['bp','rp'],[blue,rust]):
        d=a[a.band==b].sort_values('phase_weak')
        ax.axhline(0,color=navy,lw=.7)
        ax.scatter(d.phase_weak,d.residual_weak*100,color=c,s=21,alpha=.8)
        ax.plot(d.phase_weak,d.weak_scaled*100,color=navy,lw=1.7)
        ax.set_title('Gaia '+b.upper()+('   /   blue' if b=='bp' else '   /   red'))
        ax.set_xlabel('Phase of the 0.94055-day cycle');ax.set_ylabel('Residual light loss (%)')
    for ax in plt.gcf().axes:ax.set_ylim(-1.08*max(abs(100*a.residual_weak)),1.08*max(abs(100*a.residual_weak)))
    save('colour')
def orbit():
    a=pd.read_csv('../history/gaps.csv').query("target=='L07352' and form==2 and part!=0")
    ax,b=panels()
    ax.set_title('LMC-07352   /   historical test')
    for band,c in [('MACHO_B',blue),('MACHO_R',rust)]:
        d=a[a.band==band]
        ax.errorbar(d.day,d.measured,d.local_error,fmt='o',color=c,capsize=4,label=band.replace('_',' '))
        ax.scatter(d.day,d.free,marker='x',color=navy,s=50)
    ax.scatter([],[],marker='x',color=navy,label='Predicted');ax.legend(loc='upper right',fontsize=8)
    ax.set_xlabel('HJD − 2450000 (days)');ax.set_ylabel('Gap (orbital cycles)')
    q=pd.read_csv('removals.csv').query("name=='L07352'")
    b.set_title('Omit one 500-day interval')
    b.axhline(15.20065381,color=rust,lw=1.4,label='Full fit')
    b.scatter(q.start+250,q.U,color=green,s=25)
    b.set_xlabel('Interval centre (HJD − 2450000)');b.set_ylabel('Apsidal period (years)');b.legend(loc='lower left',fontsize=9)
    save('history')
if __name__=='__main__':timing();waves();colour();orbit()
def reversals():
    d=pd.concat(pd.read_csv(p) for p in glob('season_*.csv'))
    for ax,n,P in zip(panels(),['350456','306321'],[.7414383,.2803434]):
        ax.set_title('OGLE-BLG-ECL-'+n)
        both=d[(d.name.str.endswith(n))&d.era.isin(['3I','4I'])].sort_values('day').copy()
        both['shift']=np.unwrap(both.delay.values,period=.5)
        # Use one continuous branch, closest to the catalogue phase at the end.
        both['shift']-=.5*np.round(both['shift'].iloc[-1]/.5)
        for era,c in [('3I',blue),('4I',green)]:
            g=both[both.era==era]
            ax.errorbar(g.day,g['shift']*P*1440,g.error*P*1440,fmt='o-',lw=1.2,ms=5,color=c,label='OGLE '+('III' if era=='3I' else 'IV'))
        ax.set_xlabel('HJD − 2450000 (days)');ax.set_ylabel('Timing shift (minutes)');ax.legend(loc='upper right' if n=='306321' else 'upper left',fontsize=8)
    save('reversals')
if __name__=='__main__':reversals()
def gaia():
    a=pd.read_csv('gaia_predictions.csv')
    for ax,tag in zip(panels(),['116892','04686']):
        g=a[(a.stage=='early')&(~a.fixed)&a.name.str.endswith(tag)]
        ax.set_title(g.name.iloc[0])
        ax.scatter(g.iloc[:,-1]*100,g.iloc[:,-3]*100,s=26,color=green)
        x=np.linspace(*ax.get_xlim())
        ax.plot(x,x,color=navy,lw=1)
        ax.set_xlabel('Predicted loss (%)');ax.set_ylabel('Observed loss (%)')
    save('gaia')
if __name__=='__main__':gaia()
def pairs():
    a=pd.read_csv('halves.csv')
    for ax,tag,period in zip(panels(),['194940','280041'],[.4654535,.3709233]):
        d=a[a.name.str.endswith(tag)&a.era.isin(['3I','4I'])].copy()
        d['year']=np.floor((d.day-50)/365.25)
        g=d.pivot(index=['era','year'],columns='half',values='delay').dropna()
        g=(g-g.groupby(level=0).transform('mean'))*period*1440
        ax.plot([-26,32],[-26,32],lw=1,color=navy)
        for k,col,name in [('3I',blue,'OGLE III'),('4I',green,'OGLE IV')]:
            q=g.loc[k]
            ax.scatter(q[0],q[1],color=col,s=30,label=name,alpha=.9)
        ax.set_title('OGLE-BLG-ECL-'+tag)
        ax.set_xlim(-26,32);ax.set_ylim(-26,32)
        ax.set_xlabel('First half shift (min)');ax.set_ylabel('Second half shift (min)')
        ax.legend(loc='upper left',fontsize=9)
    save('agreement')
if __name__=='__main__':pairs()
