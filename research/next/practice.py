"""Anonymous exercises from two additional OGLE-III disk series, held out of the guide."""
from stars import *
import matplotlib.pyplot as plt
from charts import save,style,navy,blue
names=['OGLE-GD-ECL-000002','OGLE-GD-ECL-000003']
a=cat('gd');fig,axes=plt.subplots(1,2,figsize=(10.5,3.7))
fig.subplots_adjust(top=.80,left=.085,right=.98,wspace=.26,bottom=.19)
for k,(n,ax)in enumerate(zip(names,axes)):
    t,m,s=curve(n,3);q=a.loc[n]
    phase=((t-q.E)/q.P)%1
    i=np.rint(phase*80).astype(int)%80
    z=pd.DataFrame(dict(phase=i/80,m=m)).groupby('phase').m.median()
    print(n,len(t),q.P,z.nlargest(3).to_string(),z.max()-z.min())
    style(ax);ax.plot(z.index,z-z.min(),'.-',color=blue,lw=1.2,ms=5)
    ax.set_xlabel('Orbital phase');ax.set_title('Field '+('A'if k==0 else 'B')+f'   /   {q.P:.4f} days',loc='left')
    ax.invert_yaxis()
axes[0].set_ylabel('Dimming (magnitudes)')
save(fig,'exercise')
