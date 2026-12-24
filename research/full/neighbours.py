"""Geometric, period and epoch agreement between Kepler triggers and nearby binaries."""
from pathlib import Path
import sys, json
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from kepleris.anomalies.catalog import EBS,cached
out=Path(__file__).parent
root=Path(sys.argv[1])
table=cached(EBS,root.parent/'catalog'/'check1').read_text().split('#Table',2)[1].splitlines()
rows=[]
for l in table:
    col=l.split('\t')
    if len(col)==22 and col[4].strip().isdigit():
        rows.append([float(col[j]) if col[j].strip() else np.nan for j in [4,7,9,20,21]])
eb=pd.DataFrame(rows,columns=['id','p','epoch','ra','dec']).dropna()
eb=eb[(eb.epoch>54000)&(eb.p>0)].reset_index(drop=True)
t=pd.read_csv(root/'tce.csv',low_memory=False)
koi=pd.read_csv(root/'koi.csv',low_memory=False)
t=t.dropna(subset=['ra','dec','tce_period','tce_time0bk','tce_duration'])
t=t[(t.tce_period>0)&(t.tce_duration>0)].reset_index(drop=True)
def xyz(frame):
    a,b=np.deg2rad(frame[['ra','dec']].values).T
    return np.column_stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)])
x=xyz(t);y=xyz(eb)
pairs=cKDTree(x).sparse_distance_matrix(cKDTree(y),np.deg2rad(60/3600),output_type='coo_matrix')
i,j=pairs.row,pairs.col
sep=np.rad2deg(2*np.arcsin(pairs.data/2))*3600
nonself=t.kepid.values[i]!=eb.id.values[j]
i,j,sep=[a[nonself] for a in [i,j,sep]]
p=t.tce_period.values[i]
e=eb.p.values[j]
factors=np.array([.5,1,2,3,4])
r=factors[abs(p[:,None]/e[:,None]-factors).argmin(axis=1)]
p0=r*e
drift=1400*abs(1/p-1/p0)
ok=(drift<=.04)&(abs(1-p/p0)<.001)
rounded=np.minimum(p,e)
dif=t.tce_time0bk.values[i]-(eb.epoch.values[j]-54833)
phase=abs((dif/rounded+.5)%1-.5)
tol=np.minimum(.06,(t.tce_duration.values[i]/48+.02043365)/rounded)
selected=np.flatnonzero(ok&(phase<=tol))
result=[]
for ix in selected:
    a=t.iloc[i[ix]]
    b=eb.iloc[j[ix]]
    g=koi[(koi.kepid==a.kepid)&(abs(koi.koi_period/a.tce_period-1)<.001)]
    result.append([int(a.kepid),int(a.tce_plnt_num),int(b.id),sep[ix],a.tce_period,b.p,r[ix],drift[ix],phase[ix],tol[ix],a.tce_depth,a.tce_model_snr,','.join(g.kepoi_name),','.join(g.koi_disposition)])
df=pd.DataFrame(result,columns='target tce binary arcsec trial_days eb_days ratio drift phase tolerance depth snr koi disposition'.split()).sort_values('arcsec')
df.to_csv(out/'neighbours.csv',index=False,float_format='%.9g')
rng=np.random.default_rng(327)
# Keep all sky pairs and trigger periods fixed, apply one random epoch shift per EB.
group=np.unique(j[ok],return_inverse=True)[1]
shifts=rng.random((10000,len(set(group))))[:,group]
sim=abs(((dif[ok]+shifts*e[ok])/rounded[ok]+.5)%1-.5)
n=(sim<=tol[ok]).sum(axis=1)
report=dict(tce=len(t),binary_rows=len(eb),pairs=len(i),periods=int(sum(ok)),matches=len(df),targets=df.target.nunique(),ebs=df.binary.nunique(),draws=len(n),mean=float(n.mean()),maximum=int(n.max()),at_least=int(sum(n>=len(df))))
print(report,df.disposition.value_counts(),df.head(8).to_string(index=False))
(out/'coincidence.json').write_text(json.dumps(report,indent=2)+'\n')
