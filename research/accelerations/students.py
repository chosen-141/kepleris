"""Construct an unlabeled observing exercise from historical OGLE measurements."""
from figures import *
from common import catalog,series
def run():
    turns=pd.read_csv('rotations.csv')
    blind=turns.iloc[[2,6,0]]
    fig,axes=plt.subplots(3,1,figsize=(8.1,5.2),layout='constrained')
    for ax,(_,r),lab in zip(axes,blind.iterrows(),'ABC'):
        t,m,s=series(r['name'])
        phase=(t-r.E)/r.P%1
        for ok,c in [(t<7400,teal),(t>=9000,rust)]:
            centers=np.arange(.33,.68,.008)
            f=10**(-.4*(m-np.median(m[ok])))
            y=[np.median(f[j]) if (j:=ok&(abs(phase-p)<.004)).sum()>1 else np.nan for p in centers]
            ax.plot(centers,y,'o-',ms=3,color=c,lw=1)
        ax.set_ylabel('Relative light');ax.set_title('Observation '+lab,loc='left')
    axes[-1].set_xlabel('Phase near the second dip');finish(fig,'practice')
    print(blind[['name','P','U']])
    print(pd.read_csv('bridge2_early.csv').set_index('name').loc[blind.name,['q','sep']])
    print(pd.read_csv('bridge2_late.csv').set_index('name').loc[blind.name,['q','sep']])
if __name__=='__main__':run()
