"""OGLE-predicted timing versus TESS harmonics. Equal-weight year-group sensitivity."""
from figures import panels,save,load,green,rust,navy,plt,np,pd
from cloud_fit import design
q=load('space_phase')
a=load('cloud_models').query("model=='cycle'").set_index('name')
points=[];jack=[]
for ax,(n,g) in zip(panels(),q.query('aperture==0').groupby('name')):
    m=a.loc[n]
    for h,z in g.groupby('harmonic'):
        z=z.sort_values('day')
        t=z.day.values
        year=np.floor((t-1544.5)/365.25).astype(int)+2000
        y=np.unwrap(z.phase.values,period=1/h)*m.P*1440
        L=design(t,0)
        u=design(t,m['T'])[:,2:]@np.array([m.cos,m.sin])*m.P*1440
        for k in [0,*np.unique(year)]:
            b=year!=k
            scale=np.linalg.lstsq(np.column_stack([L,u])[b],y[b],rcond=None)[0][-1]
            jack.append([n,h,k,scale])
        def remove(x):return x-L@np.linalg.lstsq(L,x,rcond=None)[0]
        X,Y=remove(u),remove(y)
        points.extend([n,h,i,j,x,v] for i,j,x,v in zip(z.sector,year,X,Y))
        ax.scatter(X,Y,s=26,alpha=.8,color=green if h==2 else rust,marker='o' if h==2 else '^',label='Harmonic '+str(h))
    lim=21 if 'SMC' in n else 53
    ax.plot([-lim,lim],[-lim,lim],lw=1,color=navy,zorder=0)
    ax.set(xlim=(-lim,lim),title=n,ylabel='TESS shift (minutes)',xlabel='OGLE prediction (minutes)')
    ax.legend(fontsize=8,loc='upper left')
save('independent_phase')
pd.DataFrame(points,columns='name harmonic sector year predicted_min measured_min'.split()).to_csv('phase_plot.csv',index=False,float_format='%.8g')
d=pd.DataFrame(jack,columns='name harmonic omitted scale'.split())
d.to_csv('omit_year.csv',index=False,float_format='%.8g')
print(d.groupby(['name','harmonic']).scale.agg(['min','max']))
