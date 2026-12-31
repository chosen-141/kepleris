from galaxy import *
from collect import base,ThreadPoolExecutor,requests,hashlib
def rank():
    d=ii('blg',3).join(cat('blg'))
    a=d[(d.n0>=250)&(d.P>.42)&(d.P<12)&(d.err0<.035)&(d.A>.10)].copy()
    rows=[]
    for e in a.itertuples():
        t,m,s=curve(e.Index,3)
        h=peaks(t,m,s,e.P,e.E)
        rows.append([e.Index,*h[:,0],h[:,3].min(),h[:,4].min(),min(h[:,2])])
    g=pd.DataFrame(rows,columns='name p q score count depth'.split()).set_index('name').join(a)
    g['eccentric']=abs(g.q-g.p-.5)*np.minimum(100,g.score)
    g['change']=g.A/(g.rms0+.002)
    print(len(g),flush=True)
    out=[]
    for tag,x in [('eccentric',g[(abs(g.p)<.05)&(g['count']>=8)&(g.depth>.045)&(g.score>12)]),('change',g[(abs(g.m0-g.I)<.08)&(g.P<4)])]:
        y=x.nlargest(64,tag).copy()
        y['reason']=tag;out.append(y)
        print(tag,y[['P','p','q','rms0','A',tag]].head(5).round(3).to_string(),flush=True)
    z=pd.concat(out);z=z[~z.index.duplicated()]
    z=z.join(extra('blg',set(z.index)))
    z.to_csv('bulgetargets.csv',float_format='%.8g')
    return z
def fetch(n):
    url=base+'blg/ecl/phot_ogle4/I/'+n+'.dat'
    f=V/(n+'.dat')
    try:
        if not f.exists():
            r=requests.get(url,timeout=40)
            r.raise_for_status()
            np.fromstring(r.text[:13],sep=' ')[0]
            f.write_bytes(r.content)
        b=f.read_bytes();x=np.loadtxt(f)
        return [n,url,len(b),hashlib.sha256(b).hexdigest(),len(x)]
    except Exception as e:print(n,str(e)[:75],flush=True)
def late(n):
    t,m,s=np.loadtxt(V/(n+'.dat')).T
    t=t-2450000
    j=(s>0)&(s<=.30)&(m>9)&(m<25)
    return t[j],m[j],s[j]
if __name__=='__main__':
    a=rank()
    with ThreadPoolExecutor(2)as ex:
        u=[x for x in ex.map(fetch,a.index) if x]
    pd.DataFrame(u,columns='name url bytes sha256 n'.split()).to_csv('bulgeinputs.csv',index=False)
