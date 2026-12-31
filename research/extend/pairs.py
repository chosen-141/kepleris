"""Time-split stress test of neighbouring catalogue waveforms and control frequencies."""
from neighbours import pd,np,coords,harmonics,curve
b=coords()
rows=[]
for r in pd.read_csv('overlap.csv').itertuples():
    if r.n<100:continue
    t,m,e=curve(r.name,4); w=1/np.hypot(e,np.median(e));w/=w.mean()
    f=1/b.loc[r.name,'P'];g=1/b.loc[r.neighbour,'P']
    x=np.column_stack([np.ones(len(t)),harmonics(t,f,10)])
    y=m-np.median(m)
    for rev in [0,1]:
        a=(t<np.median(t))^bool(rev)
        def score(freq):
            z=x if not freq else np.column_stack([x,harmonics(t,freq,6)])
            B=z[a].T*w[a]**2
            q=np.linalg.solve(B@z[a]+np.eye(z.shape[1])*.1,B@y[a])
            return np.sqrt(np.mean((y[~a]-z[~a]@q)**2))
        base=score(None);match=score(g)
        fake=np.array([score(g+k/np.ptp(t))for k in range(-50,51) if k])
        rows.append([r.name,r.neighbour,r.arcsec,rev,sum(~a),base,match,1-match/base,np.median(fake),sum(fake<=match)])
d=pd.DataFrame(rows,columns='name neighbour arcsec reverse test single double gain median_control asgood100'.split())
d.to_csv('pairs.csv',index=False,float_format='%.9g')
print(d.round(4).to_string(index=False))
