import matplotlib as mpl,matplotlib.pyplot as plt
from compare import *
mpl.rcParams.update({'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#9aacbf','font.size':10,'svg.fonttype':'none','svg.hashsalt':'KEPLERIS','axes.titleweight':'bold','axes.titlecolor':'#193655','text.color':'#17334e'})
sky='#107e72';rust='#ae4322';navy='#254e87';grey='#638099'
def main():
    a=pd.read_csv('matches.csv')
    r=pd.read_csv('gaia.csv').query('sample=="clean"')
    d=pd.read_csv('visits.csv')
    f=plt.figure(figsize=(11.8,8.25))
    gs=f.add_gridspec(2,2,left=.083,bottom=.089,right=.975,top=.94,wspace=.26,hspace=.42)
    x=f.add_subplot(gs[0,0])
    y=np.arange(1,22)
    x.scatter(y,a.sep,s=29,color=sky,label='Nearest')
    x.scatter(y,a.second,s=29,color=rust,label='Next nearest')
    x.set(yscale='log',ylabel='Distance to Gaia source (arcsec)',xticks=[1,5,10,15,21],xlabel='Field, sorted by first Kepler ID')
    x.grid(axis='y',alpha=.18);x.legend(frameon=False,ncol=2,loc='center')
    x.set_title('A    Positions predicted by Kepler',loc='left',pad=12)
    z=f.add_subplot(gs[0,1])
    tt=pd.read_csv('duty.csv').query('sample=="main" and factor==1')
    for i,k in enumerate(tt.k1):
        v=r[r.k1==k].iloc[0]
        for e,h in [(v.BKJD,v.H),(v.BKJD2,v.H2)]:
            ph=((e-v.BKJD)/v.K_days+.15)%1-.15
            z.plot([ph-h/(2*v.K_days),ph+h/(2*v.K_days)],[i]*2,lw=8,color='#b5cde0',solid_capstyle='butt')
        j=tt[tt.k1==k].faintest.iloc[0]
        z.scatter(((j-v.BKJD)/v.K_days+.15)%1-.15,i,s=36,c=rust if abs(v.Gaia_days/v.K_days-1)>.01 else sky,zorder=4)
    z.set(yticks=np.arange(7),yticklabels=list(map(str,tt.k1)),xlabel='Cycle relative to primary eclipse',xlim=(-.15,.85),ylim=(6.7,-.7))
    z.set_title('B    Faintest Gaia visit in each field',loc='left',pad=12)
    x=f.add_subplot(gs[1,0])
    h=d[d.k1==5866104]
    rank=h.G.rank(ascending=False)
    x.axvspan(-11.78/2,11.78/2,color='#d6e3f0')
    x.scatter(24*h.d2,h.G-np.median(h.G),color=navy,s=30)
    x.set(xlim=(-28,28),xlabel='Hours from predicted secondary eclipse',ylabel='Dimming in Gaia G (mag)')
    for i,j in enumerate(h[h.G>17.95].sort_values('bkjd').itertuples()):
        x.annotate('BKJD %.2f'%j.bkjd,(24*j.d2,j.G-np.median(h.G)),(40 if i else -93,3 if i else -17),textcoords='offset points',arrowprops={'arrowstyle':'-','color':grey},fontsize=9)
    x.set_title('C    A 36.98-day eclipse near KIC 5866104',loc='left',pad=12)
    z=f.add_subplot(gs[1,1])
    y=d[d.k1==5467102]
    ph=lambda t:((t-134.272)/2.84576+.2)%1-.2
    z.scatter(ph(y.bkjd),y.G-y.G.median(),c=navy,label='Gaia G',s=28)
    R=pd.read_csv('ztf.csv');R=R[R.k1==5467102]
    K=pd.read_csv(C/'ztf5467102')
    for j,c in zip(['zg','zr'],[sky,rust]):
        S=K[(K.filtercode==j)&(K.catflags==0)&(K.magerr>0)&(K.magerr<.2)]
        z.scatter(ph(S.hjd-2454833),S.mag-S.groupby('oid').mag.transform('median'),color=c,marker='x',s=20,lw=1,label='ZTF '+j[1])
    z.set(xlabel='Cycle relative to 2.846-day Kepler clock',ylabel='Dimming from median (mag)')
    z.legend(frameon=False,loc='upper right',fontsize=9)
    z.set_title('D    Independent recovery near KIC 5467102',loc='left',pad=12)
    f.savefig('clocks.svg',metadata={'Date':None})
    f.savefig(C/'figure.png',dpi=65)
if __name__=='__main__':main()
