from blgmodel import *
from timing import solve
from pathlib import Path
def run():
    q=pd.read_csv('blgmodel.csv')
    output=[];separate=[];points=[];stats=[]
    for tag in stars:
        n='OGLE-BLG-ECL-'+tag
        r=cat('blg').loc[n]
        t,m,s=late(n)
        for key,j in [('pre',t<8400),('after',(t>8400)&(t<9450)),('recent',t>9450),('latest',t>10000)]:
            if sum(j)<50:continue
            d=t[j],m[j],s[j]
            g=peaks(*d,r.P,r.E)
            for k,smooth in [(2,1),(3,3)]:
                v=fit(d,r.P,r.E,*g[:,0],k,smooth)
                points.append(dict(name=n,stage=key,k=k,**v))
        sols=q[q.tag==int(tag)]
        for f in sorted(V.glob('B'+tag+'-s*.summary')):
            j=int(f.stem.split('-s')[1]);p=f.with_suffix('.npz')
            stats.append([tag,j,*map(float,f.read_text().split(',')),p.exists()])
            if not p.exists():continue
            d=np.load(p);t,Y,err=d['t'],d['Y'].astype(float),d['s']
            phase=((t-r.E)/r.P)%1
            if tag=='116892':
                for a in range(4):
                    g=solve(tag,t,phase,phase,Y[:,a],np.ones(len(t)))[0]
                    separate.append(dict(tag=tag,sector=j,time=t.mean(),ap=a,**g))
            for _,u in sols[sols['mode'].isin(['prior','all','fixed'])].iterrows():
                z=u['b a e w U i R A B quad'.split()].to_numpy(float)
                x=visible(t,phase,z,u.ratio,u.limb)
                x-=x.mean()
                pred=gap(np.array([t.mean()]),6000,z[2],np.degrees(z[3]),z[4],z[5])[0]
                for a in range(4):
                    num=x@Y[:,a]/err[a]**2;den=x@x/err[a]**2
                    output.append([n,j,t.mean(),len(t),a,u['mode'],pred,num,den,num/den,num/np.sqrt(den)])
    d=pd.DataFrame(output,columns='name sector time n ap model prediction num den scale score'.split())
    d.to_csv('bspace.csv',index=False,float_format='%.8g')
    pd.DataFrame(points).to_csv('recent.csv',index=False,float_format='%.7g')
    pd.DataFrame(separate).to_csv('bgap.csv',index=False,float_format='%.7g')
    pd.DataFrame(stats,columns='tag sector raw center field err usable'.split()).to_csv('bquality.csv',index=False)
    print(d[d.name.str.endswith('116892')&(d.ap==0)].round(4).to_string(index=False))
if __name__=='__main__':run()
