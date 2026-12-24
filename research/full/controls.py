"""Unmask only the first or second highest catalogue S/N confirmed signal within the search range."""
from search import *
root=Path(sys.argv[1])
second='--second' in sys.argv
if second:sys.argv.remove('--second')
short='--short' in sys.argv
if short:sys.argv.remove('--short')
cap='--cap' in sys.argv or short
if '--cap' in sys.argv:sys.argv.remove('--cap')
label='short' if short else 'capped' if cap else 'recover'
if second: label+='2'
f=pd.read_csv(out/'systems.csv')
f['kic']=f.file.str[4:13].astype(int)
d=pd.read_csv(root/'koi.csv',low_memory=False)
g=d[d.kepid.isin(f.kic)&d.koi_disposition.eq('CONFIRMED')&d.koi_period.between(.52,31.9)].sort_values('koi_model_snr',ascending=False)
g=g[g.groupby('kepid').cumcount()==int(second)]
step_index=int(sys.argv[2]) if len(sys.argv)>2 else 0
workers=int(sys.argv[3]) if len(sys.argv)>3 else 1
for r in g.iloc[step_index::workers].itertuples():
    dest=root/f'{r.kepid}.{label}'
    if dest.exists():continue
    files=[root/fn for fn in f.loc[f.kic==r.kepid,'file']]
    t,y,a,q,s=clean(files,d[(d.kepid==r.kepid)&(d.kepoi_name!=r.kepoi_name)],window=.6 if short else 1.5,winsor=cap)
    i=np.rint((t-t.min())/step).astype(int)
    b=fftsearch(np.bincount(i,weights=(y-y.mean())/s),np.bincount(i),root/'fold.so')
    p,score,epoch,h=b[np.argmax(b[:,1]),:4]
    p*=step
    epoch=t.min()+step*epoch
    err=abs(p/r.koi_period-1)
    phase=abs(((epoch-r.koi_time0bk)/r.koi_period+.5)%1-.5)*r.koi_period*24
    row=dict(kic=r.kepid,name=r.kepler_name,koi_days=r.koi_period,found_days=p,error=err,score=score,phase_offset_h=phase,koi_hours=r.koi_duration,koi_ppm=r.koi_depth,scatter=s,period_match=err<.01,also_epoch=err<.01 and phase<r.koi_duration/2)
    pd.DataFrame([row]).to_csv(dest,index=False)
    print(r.kepler_name,p,err,phase,flush=True)
if workers==1:
    pd.concat([pd.read_csv(root/f'{k}.{label}') for k in g.kepid]).to_csv(out/(label+'.csv' if cap else 'controls.csv'),index=False,float_format='%.10g')
