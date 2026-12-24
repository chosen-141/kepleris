"""Can the Kepler two-frequency fit predict second-harmonic TESS estimates?"""
from orbit import *
from itertools import product
t,q,y,a=np.load(root/'residual.npy').T
m=abs(((t-t0)/P+.5)%1-.5)*P>.12
g=json.loads((out/'phase.json').read_text())['neighbor']
tess=root.parent/'independent'
def design(t,f):
    return np.column_stack([np.ones(len(t)),series(t,1/P),series(t,2/P),series(t,3/P),series(t,f)])
coeff=fit(design(t,g),y,m)
measure=pd.read_csv(out.parent/'independent'/'fits.csv')
modes=pd.read_csv(out.parent/'independent'/'modes.csv')
rows=[]
for f in pd.read_csv(out.parent/'independent'/'inputs.csv').filename:
    with fits.open(tess/f,memmap=False) as hd:
        d=hd[1].data
        sector=hd[0].header['SECTOR']
        use=(d['QUALITY']==0)&np.isfinite(d['TIME']+d['SAP_FLUX']+d['PDCSAP_FLUX'])
        tt=d['TIME'][use]+2167
        use=abs(((tt-t0)/P+.25)%.5-.25)*P>.1
        tt=tt[use]
        x=(tt-tt.mean())/14
        nu=modes[modes.sector==sector].values[0,1:9]
        W=np.column_stack([design(tt,g)[:,:7],x,x*x,*[series(tt,v) for v in nu]])
        b=measure.query('sector==@sector and flux=="PDCSAP" and degree==2 and modes==8').iloc[0]
        pred=np.linalg.lstsq(W,design(tt,g)@coeff,rcond=None)[0]
        fixed=coeff[3:5]
        obs=np.array([b.cos2,b.sin2])
        rows.append([sector,*obs,*fixed,*pred[3:5],np.sum((obs-fixed)**2),np.sum((obs-pred[3:5])**2)])
v=pd.DataFrame(rows,columns='sector c2 s2 fixed_c fixed_s pred_c pred_s error_fixed error_free'.split())
v.to_csv(out/'external.csv',index=False,float_format='%.7g')
print(v.round(1).to_string(index=False))
print(v[['error_fixed','error_free']].mean())
