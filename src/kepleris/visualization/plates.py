"""Vector evidence plots. No interpolation across missing observing windows."""
import argparse
from pathlib import Path
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from kepleris.preprocessing.curves import read
from kepleris.transits.oscillators import clean
from kepleris.transits.boxes import phase
from kepleris.crossmatching.ephemerides import lookup
mpl.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'kepleris','axes.spines.right':False,
                      'axes.spines.top':False,'font.size':10,'axes.titleweight':'bold',
                      'axes.titlelocation':'left','axes.labelcolor':'#21384b','axes.edgecolor':'#627386'})
colors=['#086978','#ba492b']

def save(fig,name):
    fig.savefig('candidates/'+name+'.svg',metadata={'Date':None},bbox_inches='tight')
    plt.close(fig)

def flare(root):
    fig,ax=plt.subplots(2,1,figsize=(8,5),sharex=True,layout='constrained')
    file=next((root/'data').glob('*271891181*fits'))
    meta,(t,f,s,b,x,y)=read(file)
    dt=t-1329.7056918
    window=abs(dt)<.068
    shoulder=(abs(dt)>.07)&(abs(dt)<.13)
    for i,z in enumerate([f,s]):
        a=100*(z/np.polyval(np.polyfit(dt[shoulder],z[shoulder],1),dt)-1)
        ax[0].plot(dt[window]*1440,a[window],'.',ms=4,color=colors[i],label=['PDCSAP','SAP'][i])
    ax[0].axvline(20,color='gray',ls=':',lw=1,label='Excluded cadence')
    ax[0].legend(ncol=3,fontsize=8)
    ax[0].set(title='TIC 271891181   /   Sector 1',ylabel='Flux excess (%)')
    for i,z in enumerate([x,y]):
        ax[1].plot(dt[window]*1440,1000*(z[window]-np.median(z[shoulder])),'.',ms=4,color=colors[i],label=['Column','Row'][i])
    ax[1].legend(ncol=2,fontsize=8)
    ax[1].set(xlabel='Minutes from BTJD 1329.705692',ylabel='Centroid shift (mpix)')
    save(fig,'TIC271891181')

def control(root,kic):
    fig,axes=plt.subplots(1,2,figsize=(9,3.2),sharey=True,layout='constrained')
    known=lookup('KIC '+str(kic),root)[0]
    for i,file in enumerate(sorted((root/'catalog').glob(f'*{kic}-*fits'))):
        m,a=read(file)
        z,fs=clean(a)
        dt=phase(a[0],known['period'],known['epoch'])*24
        d=pd.DataFrame(dict(time=dt,ppm=z))
        d=d[abs(d.time)<7].groupby(np.floor(d.time*3)).ppm
        center=(d.mean().index+.5)/3
        ax=axes[i]
        ax.axhline(0,color='#98a4aa',lw=1)
        ax.errorbar(center,d.mean(),yerr=d.sem(),color=colors[i],fmt='.-',lw=.9,ms=5)
        ax.set(xlabel='Hours from KOI epoch',title=f'KIC {kic}   /   Q{m["segment"]}')
    axes[0].set_ylabel('Residual flux (ppm)')
    save(fig,'KIC'+str(kic))

def triplet(root):
    f=next((root/'focus').glob('*s0097*231090784*lc.fits'))
    _,(t,y,*_)=read(f)
    table=pd.read_csv('results/predictions.csv').query('sector==97')
    fig,axes=plt.subplots(2,4,figsize=(10,4.8),sharex=True,sharey=True,layout='constrained')
    for ax,row in zip(axes.flat,table.itertuples()):
        u=t-row.btjd
        ref=np.median(y[(abs(u)>.025)&(abs(u)<.07)])
        select=abs(u)<.035
        ax.plot(u[select]*1440,100*(y[select]/ref-1),'.',ms=3,color=colors[int(0<=row.cycle<=2)])
        ax.axhline(0,color='#98a4aa',lw=.6)
        ax.set_title(f'{row.btjd:.4f}',fontsize=10)
    fig.supylabel('PDCSAP excess (%)',fontsize=10)
    fig.supxlabel('Minutes from predicted centre (BTJD above each window)',fontsize=10)
    fig.suptitle('TIC 231090784   /   Sector 97   /   7.04648-day spacing',fontsize=13)
    save(fig,'triplet')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    root=p.parse_args().root
    flare(root)
    triplet(root)
    for k in [7515679,8916492]:
        control(root,k)
