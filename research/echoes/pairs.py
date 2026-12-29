"""Triangulate repeated transit-like losses on neighboring DR25 targets."""
from pathlib import Path
import pandas as pd, numpy as np,io,itertools,sys,json
from scipy.spatial import cKDTree
def unit(ra,dec):
    r,d=np.radians(ra),np.radians(dec)
    return np.column_stack([np.cos(r)*np.cos(d),np.sin(r)*np.cos(d),np.sin(d)])
def main(folder):
    D=Path(folder)
    t=pd.read_csv(D/'tce.csv',low_memory=False)
    k=pd.read_csv(D/'koi.csv',low_memory=False)
    eb=pd.read_csv(io.StringIO((D/'variables').read_text().split('#Table')[1]),skiprows=1,comment='#',sep='\t',dtype=str).iloc[2:]
    ebs=set(eb.KIC.astype(int))
    P=t.tce_period.values;E=t.tce_time0bk.values
    H=t.tce_duration.values/24
    R=t.ra.values;F=t.dec.values
    I=t.kepid.values
    J=t.tce_plnt_num.values
    def check(i):
        matches=k[(k.kepid==I[i])&(abs(k.koi_period-P[i])<.0005*P[i])]
        if not len(matches):return '-','-',-1,-1
        m=matches.iloc[0]
        return m.kepoi_name,m.koi_disposition,m.koi_fpflag_ec,m.koi_fpflag_co
    # restrict to sufficiently rapid events that instrumental year coincidences are less problematic
    h=np.flatnonzero((P<100)&(P>=.5)&(H<1)&(t.tce_num_transits.values>=6))
    tree=cKDTree(unit(R[h],F[h]))
    i,j=h[tree.query_pairs(100/206265,output_type='ndarray')].T
    mask=I[i]!=I[j]
    i,j=i[mask],j[mask]
    out=[];n=len(i)
    x,y=t.tce_dikco_mra.values,t.tce_dikco_mdec.values
    s=t.tce_dikco_msky_err.values
    dep=t.tce_depth.values
    for a,b in [(1,1),(2,1),(1,2),(2,3),(3,2),(3,1),(1,3),(1,4),(4,1)]:
        drift=1460*abs(a*P[i]-b*P[j])/(a*P[i])
        # time disagreement at center, in units of period gcd
        gcd=(P[i]/b+P[j]/a)/2
        mid=(E[i]+P[i]*np.rint((850-E[i])/P[i]))-(E[j]+P[j]*np.rint((850-E[j])/P[j]))
        dt=abs((mid+gcd/2)%gcd-gcd/2)
        hcut=np.clip((H[i]+H[j])/4,1/72,.1)
        for u in np.flatnonzero((drift<hcut)&(dt<hcut)):
            p,q=i[u],j[u]
            if dep[q]>dep[p]:p,q=q,p
            dx=(R[q]-R[p])*3600*np.cos(np.radians(F[p]))
            dy=(F[q]-F[p])*3600
            r=np.hypot(dx,dy)
            err=np.hypot((dx+x[q])-x[p],(dy+y[q])-y[p])
            e1=np.hypot(x[p],y[p]);e2=np.hypot(dx+x[q],dy+y[q])
            hd=np.hypot(x[p]-dx,y[p]-dy);td=np.hypot(x[q],y[q])
            out.append([I[p],J[p],P[p],dep[p],I[q],J[q],P[q],dep[q],r,24*dt[u],24*drift[u],err,s[p],s[q],e1,e2,hd,td,I[p] in ebs,I[q] in ebs,*check(p),*check(q)])
    df=pd.DataFrame(out,columns='k1 n1 p1 d1 k2 n2 p2 d2 sep dt_hr drift_hr apart se1 se2 to11 to21 to12 to22 eb1 eb2 name1 disposition1 ep1 pos1 name2 disposition2 ep2 pos2'.split())
    df=df.sort_values(['k1','n1','k2','n2'])
    df.to_csv('pairs.csv',index=False,float_format='%.9g')
    m=df[(df.se1>0)&(df.se2>0)&(df.se1<1)&(df.se2<1)&(df.apart<2.5)]
    mat=dict(eligible=len(h),kics=len(set(I[h])),comparisons=n,pairs=len(df),localized=len(m))
    print(mat)
    Path('stats.json').write_text(json.dumps(mat,indent=2)+'\n')
    print(m.to_string(index=False,max_rows=5))
    print(df.query('disposition2 in ["CANDIDATE","CONFIRMED"]').to_string(index=False,max_rows=8))
    print(m.query('eb1==False and eb2==False and ep2!=1 and ep1!=1').to_string(index=False,max_rows=10))
if __name__=='__main__':main(sys.argv[1])
