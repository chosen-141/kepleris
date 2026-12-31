"""Out-of-sample test at Hong 2022 periods, amplitudes and phases fitted here."""
from hong import *
import older
from stars import curve
from timing import template,measure
from concurrent.futures import ProcessPoolExecutor
def fit(item):
    n,r=item
    if not (X/(n+'-I.gz')).exists():return [n,0,0,0,0,0],[]
    t1,m1,s1=older.read(n) if (X/(n+'-III-I.gz')).exists() else curve(n,3);t2,m2,s2=read(n)
    t,m,s=np.r_[t1,t2],np.r_[m1,m2],np.r_[s1,s2]
    ok=(abs(m-np.median(m))<1.5)&(s<.2)
    t,m,s=t[ok],m[ok],s[ok]
    p=((t-7000)/r.original)%1
    train=t<7400
    if train.sum()<100:return [n,len(t1),len(t2),len(t),0,0],[]
    w=1/(1+(s/np.median(s))**2)
    y=m-np.median(m)
    v=template(p[train],y[train],w[train],8)
    season=np.floor((t-7400)/365.25)
    data=[]
    for k in sorted(set(season)):
        a=season==k
        if a.sum()<18:continue
        h,b,scatter,e=measure(p[a],y[a],s[a],w[a],v,.21)
        if b<.25 or b>2.5 or abs(h)>.205 or e>.04:continue
        data.append([t[a].min(),t[a].mean(),t[a].max(),h,e])
    if not data:return [n,len(t1),len(t2),len(t),0,0],[]
    lo,t,hi,y,e=np.array(data).T
    a=hi<7400;b=lo>=8800
    audit=[n,len(t1),len(t2),len(ok[ok]),sum(a),sum(b)]
    if sum(a)<8 or sum(b)<2:return audit,[]
    w=1/np.hypot(e[a],np.median(e[a]))
    T=(t-5600)/365.25
    y=np.unwrap(y,period=.5)*86400*r.original
    H=np.column_stack([T*0+1,T])
    row=[n,r.years,r.unc,sum(a),sum(b),np.std(y[a])]
    for D in [H,np.column_stack([H,T*T])]+[np.column_stack([H,np.cos(2*np.pi*T/f),np.sin(2*np.pi*T/f)])for f in (r.years,r.years*.75,r.years*1.5)]:
        c=np.linalg.lstsq(D[a]*w[:,None],y[a]*w,rcond=None)[0]
        row.extend([np.median(abs(y[b]-D[b]@c)),np.median(abs(y[a]-D[a]@c))])
    return audit,row
if __name__=='__main__':
    with ProcessPoolExecutor(2)as p:a,b=zip(*p.map(fit,table().iterrows(),chunksize=4))
    pd.DataFrame(a,columns='name nIII nIV n early late'.split()).to_csv('long_coverage.csv',index=False)
    d=pd.DataFrame([k for k in b if k],columns='name years uncert early late std line line_in quadratic quad_in sine sine_in short short_in long long_in'.split())
    d.to_csv('long_test.csv',index=False,float_format='%.8g')
    for key,g in [('all',d),('short',d[d.years<10]),('long',d[d.years>=10])]:
        c=g[['line','quadratic','sine','short','long']]
        print(key,len(g),c.median().round().to_dict(),c.gt(c.sine,axis='index').sum().to_dict())
    print(d[d.name.str.endswith('280041')].round(2))
