"""Compare G-band variability to the flux of nearby sources listed in Gaia DR3."""
from backwards import external,light,catalog,X,pd,np
from figures import panels,save,navy,green,rust
def run():
    rows=[]
    for n in pd.read_csv('centers.csv').name.unique():
        r=catalog().loc[n]
        m=pd.read_csv('mc_requests.csv')
        f=m.loc[m.key.str.startswith(n+'-gaia')&(m['size']>0),'key'].iloc[0]
        a=pd.read_csv(X/f,dtype={'source_id':str})
        sep=3600*np.hypot((a.ra-r.ra)*np.cos(np.deg2rad(r.dec)),a.dec-r.dec)
        i=sep.idxmin()
        b,t,y,s=next(z for z in external(n)if z[0]=='g')
        g=10**(-.4*y)
        amp=np.diff(np.quantile(g,[.05,.95]))[0]/np.mean(g)
        for R in (1,3,5,7):
            other=a[(sep<=R)&(a.index!=i)]
            flux=10**(-.4*(other.phot_g_mean_mag-a.phot_g_mean_mag[i]))
            rows.append([n,a.source_id[i],sep[i],a.phot_g_mean_mag[i],len(g),amp,R,len(other),flux.isna().sum(),flux.sum()])
    q=pd.DataFrame(rows,columns='name id sep G n amplitude radius others missing relative'.split())
    q.to_csv('crowd.csv',index=False,float_format='%.8g')
    print(q.round(4).to_string(index=False))
    d=pd.read_csv('early_epochs.csv').query('order==8')
    for ax,n in zip(panels(),['20642','02828']):
        a=d[d.name.str.endswith(n)]
        for key,col,label in [('line',rust,'Steady'),('quad',navy,'Quadratic'),('cycle',green,'Cycle')]:
            ax.plot(a.day,a[key]/60,'-',color=col,label=label,lw=1.6)
        ax.errorbar(a.day,a.seconds/60,a.se/60,fmt='o',color=navy,ms=4,label='OGLE IV',mec='white',mew=.5,lw=.85)
        ax.set(title=a.name.iloc[0]+'   /   later data',xlabel='HJD − 2450000 (days)',ylabel='Timing shift (minutes)')
        ax.legend(fontsize=8,ncol=2)
    save('forward')
if __name__=='__main__':run()
