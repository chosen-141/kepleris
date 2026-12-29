"""Plot the independent diagnostics for Kepler-192."""
import numpy as np,pandas as pd,matplotlib as mpl,matplotlib.pyplot as plt
mpl.rcParams.update({'font.size':10,'svg.fonttype':'none','svg.hashsalt':'K192','axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#aabfcc','axes.titleweight':'bold','axes.titlecolor':'#162943','text.color':'#16314b'})
if __name__=='__main__':
    f,(a,b)=plt.subplots(1,2,figsize=(11.2,4.9),gridspec_kw={'width_ratios':[1.25,1]})
    f.subplots_adjust(top=.8,left=.076,right=.96,bottom=.18,wspace=.37)
    d=pd.read_csv('location.csv')
    y=['b','c','d','A','B','C']
    for j,n in enumerate(y):
        for k,m in enumerate(['cubic','linear']):
            r=d[(d.signal==n)&(d.kernel==m)].iloc[0]
            a.errorbar(r.contrast,5-j+.21*(.5-k),xerr=r.se_primary,fmt='o' if k==0 else 's',color=['#007d70','#536aa4'][k],ms=5,capsize=2,label=['Cubic','Linear'][k] if j==0 else None)
        a.scatter(r.aperture,5-j,color='#b74222',marker='D',s=32,label='All loss on neighbor' if j==0 else None)
    a.set(yticks=range(6),yticklabels=y[::-1],xlabel='Loss projected toward neighbor (ppm)',ylim=(-.55,5.6))
    a.axvline(0,color='#708090',ls=':');a.axhline(2.5,color='#dbe4e9')
    a.legend(ncol=3,fontsize=8,frameon=False,loc='lower center',bbox_to_anchor=(.5,1.0),columnspacing=.5,handletextpad=.18)
    a.set_title('A   Can the pixels distinguish two stars?',loc='left',pad=36)
    t=pd.read_csv('timing.csv').query('added=="B"')
    for k,c in zip('bc',['#536aa4','#007d70']):
        z=t.query('monitored==@k')
        b.loglog(z.assumed_each_earth,z.rms_min,'o-',color=c,label='Planet '+k)
        b.axhline(float(pd.read_csv('precision.csv').query('planet==@k').median_se_min.iloc[0]),ls=':',color=c)
    b.set(ylabel='Timing change, RMS (minutes)',xlabel='Assumed mass at 33.34 days (Earth masses)',xticks=[.3,1,3,10],xticklabels=['0.3','1','3','10'],ylim=(.001,18))
    b.legend(ncol=2,frameon=False,loc='lower center',bbox_to_anchor=(.5,1))
    b.grid(alpha=.12);b.set_title('B   Simulated timing response',loc='left',pad=36)
    b.text(.34,4.4,'Typical timing errors',fontsize=9)
    f.savefig('location.svg',metadata={'Date':None})
