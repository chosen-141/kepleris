"""Direct Gaia test of the two selected timing curves."""
from gaia import *
import pandas as pd
from orbits import D,model
from curvature import prep
from second import harmonics
from external import score
import numpy as np
names=['OGLE-BLG-ECL-194940','OGLE-BLG-ECL-280041']
a=pd.read_csv('blg3_top.csv',index_col=0)
rows=a.loc[names].reset_index().to_dict('records')
with ThreadPoolExecutor(2) as pool:res=list(pool.map(get,rows))
save('bulge_requests','key url status size sha256',[a for q,c in res for a in q])
save('bulge_near','name id sep G color epoch ruwe',[a for q,c in res for a in c])
out=[]
for q,c in res:
    if not c:continue
    n,sid,sep,*_=c[0];r=a.loc[n]
    f=W/(sid+'-epoch')
    if sep>.7 or not f.exists():continue
    g=pd.read_csv(f,dtype={'source_id':str})
    assert (g.source_id==sid).all()
    u=g.g_transit_time.values+5197.5-67.184/86400
    y=g.g_transit_flux.values
    k=np.isfinite(u+y)&(y>0)&~(g.variability_flag_g_reject.eq(True)|g.rejected_by_photometry.eq(True)).values
    if k.sum()<12:continue
    u=u[k];y=1-y[k]/np.median(y[k])
    d=D[(D.name==n)&(D.error<.02)&(D.era!='4V')].sort_values('day')
    t,m,s=prep(n,'4I')
    for variant in ['catalogue','sine','ellipse']:
        info,pred=model(d,5.91 if n==names[0] else 8.84,1,variant=='ellipse')
        def design(t):
            p=(t-r.E)/r.P
            if variant!='catalogue':p-=pred(t)
            return np.column_stack([np.ones(len(t)),harmonics(p,1,6)])
        w=1/np.hypot(s,np.median(s))
        z=1-10**(-.4*(m-np.median(m)))
        beta=np.linalg.lstsq(design(t)*w[:,None],z*w,rcond=None)[0]
        stats,_=score(u,y,design(u)@beta,None)
        out.append([n,sid,variant,*stats])
pd.DataFrame(out,columns='name id model n blocks scale corr cv_rms constant rms'.split()).to_csv('bulge_test.csv',index=False,float_format='%.8g')
