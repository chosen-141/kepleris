"""Joint spatial and temporal negative controls, with explicit conditioning."""
from profiles import *
from itertools import product
def controls():
    g=collect()
    ga=pd.concat([pd.read_csv(C/f'gaia{j}',dtype={'source_id':str}) for j in range(4)],ignore_index=True)
    a=pd.read_csv('locations.csv')
    rng=np.random.default_rng(29486);N=20000
    out=[];ms=[];mult=[]
    for h in a.itertuples():
        xx=(ga.ra-h.ra)*3600*np.cos(np.deg2rad(h.dec));yy=(ga.dec-h.dec)*3600
        select=(xx**2+yy**2)<17**2
        tr=cKDTree(np.column_stack([xx[select],yy[select]]))
        phi=rng.uniform(0,2*np.pi,N);u=np.sqrt(rng.uniform(2**2,10**2,N))
        d=tr.query(np.column_stack([u*np.cos(phi),u*np.sin(phi)]))[0]
        z=tr.query(np.array([[0,0]]))[0][0]
        ms.append(d)
        out.append([h.k1,z,(d<.3).mean(),(d<=z).mean(),select.sum()])
    df=pd.DataFrame(out,columns=['k1','sep','within_03','as_close','stars'])
    df.to_csv('placebo.csv',index=False,float_format='%.8g')
    hits=(np.array(ms)<.3).sum(axis=0)
    for r in g.query('period>0').itertuples():
        s=readings(r.source)
        p,e,h,e2,h2=get_eph(r)
        for sub,sel in [('finite',s),('main',s[(s.GrVFlag==0)&(s.noisyFlag==0)]),('var',s[s.GrVFlag==0])]:
            for factor in [.5,1,1.5]:
                y=sel.Gmag.values
                t=sel.bk.values[np.argmax(y)]
                pos=abs(delta(t,p,e))<factor*h/2 or abs(delta(t,p,e2))<factor*h2/2
                phase=np.arange(100000)*p/100000
                prob=((abs(delta(phase,p,e))<factor*h/2)|(abs(delta(phase,p,e2))<factor*h2/2)).mean()
                mult.append([r.k1,sub,factor,len(y),t,pos,prob])
    m=pd.DataFrame(mult,columns='k1 sample factor n faintest in_window duty'.split())
    m.to_csv('duty.csv',index=False,float_format='%.10g')
    rows=[]
    for (s,f),v in m.groupby(['sample','factor']):
        dist=np.array([1.])
        for x in v.duty:dist=np.convolve(dist,[1-x,x])
        n=v.in_window.sum()
        rows.append([s,f,len(v),n,v.duty.sum(),sum(dist[n:])])
    z=pd.DataFrame(rows,columns='sample factor trials hits expected conditional_tail'.split());z.to_csv('joint.csv',index=False,float_format='%.10g')
    print(z.to_string(index=False))
    met={'randomizations':N,'mean':hits.mean(),'max':int(hits.max()),'observed':int((df.sep<.3).sum()),'median_separation':float(df.sep.median())}
    print(met);Path('spatial.json').write_text(json.dumps(met,indent=2)+'\n')
def parity():
    files=pd.read_csv('sources.csv').query('kind=="Kepler"')
    frames=[];mix=[]
    rng=np.random.default_rng(141)
    for f in files.file:
        k,q,t,x,s=extract(f)
        if k not in (5308419,5308387):continue
        for j,y in [('PDC',x),('SAP',s)]:
            # block-averaged primary/secondary matched contrasts on the same orbit
            def u(ep):return {int(c):v for c,tc,v in contrast(t,y,1.24146,ep,.075)}
            a=u(132.107);b=u(132.107+1.24146/2)
            for c in sorted(a.keys()&b.keys()):frames.append([k,j,q,c,a[c],b[c],a[c]-b[c]])
    a=pd.DataFrame(frames,columns='kic kind quarter orbit one two delta'.split())
    for (k,j),v in a.groupby(['kic','kind']):
        z=v.groupby('quarter').delta.sum().values
        r=v.groupby(v.orbit//10).delta.sum().values
        comb=np.array(list(product([-1,1],repeat=len(z))))@z if len(z)<=13 else rng.choice([-1,1],(100000,len(z)))@z
        p=rng.choice([-1,1],(100000,len(r)))@r
        mix.append([k,j,len(v),v.one.mean(),v.two.mean(),v.delta.mean(),v.delta.sem(),len(z),np.mean(abs(comb)>=abs(z.sum())-1.e-6),len(r),np.mean(abs(p)>=abs(r.sum())-1.e-6)])
    z=pd.DataFrame(mix,columns='kic kind paired first second difference se quarters tail_q blocks tail_10'.split())
    z.to_csv('parity.csv',index=False,float_format='%.9g')
    print(z.round(4).to_string(index=False))
if __name__=='__main__':controls();parity()
