from clockfit import *
import matplotlib.pyplot as plt
plt.rcParams.update({'svg.fonttype':'none','svg.hashsalt':'magellanic','font.size':9})
a=pd.read_csv(C/'clock.csv').set_index('name').join(catalog())
a.to_csv('clock.csv',float_format='%.10g')
a.reset_index().to_json('clock.json',orient='records',indent=1)
e=extra()
u=e[(e.note=='')&(e.alias>.003)&(e.near_df>.001)&(e.early_proj>2)&(e.middle_proj>2)&(e.late_proj>3)&(abs(e.late_ph)<.09)]
u.to_csv('additional.csv',float_format='%.8g')
z=merged('rates')
b=z.query('abs(trend)>.8 and seasons>8 and drop>.45')
b[b.note==''].nlargest(50,'diff_snr').to_csv('visibility.csv',float_format='%.7g')
print(len(u),len(a),sum(a.late_quad<a.late_lin),a.late_quad.count(),sum(e.note.str.contains('double eclipsing')&(e.score>=5.25)),e.note.str.contains('double eclipsing').sum(),flush=True)
fig,axs=plt.subplots(3,2,figsize=(10,7),layout='constrained')
rows=[];data=[]
for ax,R in zip(axs,list(a.itertuples())[0:2]+[list(a.itertuples())[4]]):
    name=R.Index;D=prepared(name);t,y,s=D
    d=np.array([R.d1,R.d2])
    jk=[]
    for g in np.unique(season(t)):
        k=season(t)!=g
        jk.append(rate(R,offset((t[k],y[k],s[k]),R,d)[0])[1])
    M=harmonic(t,y,s,R.P,R.E)
    j=(M[:,0]>0)&(M[:,12]<70)
    xx=M[j,1];x=(xx-7700)/2556.75
    p=np.arctan2(-M[j,7],M[j,6])/(4*np.pi)
    curve=x*d[0]+x*x*d[1]
    p-=np.rint((p-curve)*2)/2
    c=np.median(p-curve)
    h=np.linspace(-1,1.09,150)
    ax[0].plot(7700+h*2556.75,c+h*d[0]+h*h*d[1],color='#007775')
    ax[0].scatter(xx,p,color='#19294f',s=19)
    ax[0].set(title=name+'   /   %.2f s per year'%R.pdot,ylabel='Orbital phase offset (cycles)')
    phi=ph(t,R,d)%1;bins=np.arange(100)/100
    curves=[]
    for k,col,label in [(t<9000,'#007775','Early'),(t>=9000,'#bd510d','Late')]:
        med=np.array([np.median(y[k&(abs(delta(phi,i))<.005)]) if np.any(k&(abs(delta(phi,i))<.005)) else np.nan for i in bins])
        ax[1].plot(bins,med,color=col,label=label,lw=1.5)
        curves.append([round(v,4) if np.isfinite(v) else None for v in med])
    ax[1].invert_yaxis();ax[1].set(ylabel='I magnitude')
    for A in ax:A.grid(alpha=.16)
    rows.append([name,min(jk),max(jk),np.std(jk)*np.sqrt(len(jk)-1),299792.458*R.pdot/(86400*R.P7)])
    data.append(dict(name=name,pdot=R.pdot,curves=curves,ratio=R.late_lin/R.late_quad,n=R.n))
axs[0,1].legend(ncol=2);axs[-1,0].set_xlabel('HJD − 2450000');axs[-1,1].set_xlabel('Phase under full curved fit')
fig.savefig('curvature.svg',metadata={'Date':None})
pd.DataFrame(rows,columns=['name','leave_min','leave_max','jackknife_se','Doppler_kms_yr']).to_csv('stress.csv',index=False,float_format='%.8g')
Path(C/'show.json').write_text(json.dumps(data))
