"""Subset two light curves from the public OGLE bulk archive."""
from pathlib import Path
import os,csv
import numpy as np
import pandas as pd
from retrieve import W,sources
V=Path(os.environ['V'])
def ogle(tag):
    for j in [3,4]:
        base=str(V/f'gd_phot_ogle{j}.tar.gz')
        with open(base+'.csv')as f:
            r=next(u for u in csv.DictReader(f)if u['name']=='OGLE-GD-ECL-00'+tag and u['band']=='I')
        start,n=int(r['start']),int(r['n'])
        z=np.memmap(base+'.bin',mode='r',dtype=[('t','<i4'),('m','<i2'),('s','<i2')])[start:start+n]
        t=z['t']*1e-5;m=z['m']*.001;s=z['s']*.001
        ok=(s>0)&(s<.3)&(m>9)&(m<25)
        loss=1-10**(-.4*(m-np.median(m[ok])))
        yield j,t[ok],loss[ok],s[ok]
def gaia():
    a=pd.read_csv(W/'veb',dtype={'source_id':str})
    s=pd.read_csv(W/'summary',dtype={'source_id':str})
    f=pd.concat([pd.read_csv(W/(k+'dr0.004'),dtype={'source_id':str})for k in ['1749','5881']])
    f=f[f.source_id.isin(list(sources.values())+['5338024091269325824'])].copy()
    f=f.merge(s[['source_id','num_selected_g_fov','mean_obs_time_g_fov','range_mag_g_fov']],how='left')
    cols='source_id frequency frequency_error global_ranking reduced_chi2 derived_primary_ecl_depth derived_secondary_ecl_depth'.split()
    f=f.merge(a[cols],how='left')
    f['period']=1/f.frequency
    f.to_csv('gaia.csv',index=False,float_format='%.12g')
    print(f[['source_id','period','ruwe','ipd_frac_multi_peak','num_selected_g_fov']].to_string(index=False))
if __name__=='__main__':gaia()
