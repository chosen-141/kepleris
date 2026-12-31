"""TESS delay profiles compared with predictions frozen by OGLE. Units seconds."""
from forced import *
def run():
    ids=set(pd.read_csv('deep.csv').name)
    U=pd.read_csv('stress.csv',index_col=0)
    rows=[]
    for n,P,clock in models():
        if n not in ids:continue
        t,y,s,p,w=design(n,'I',clock)
        a=t<7400
        v=template(p[a],light(y[a]),w[a],8)
        r=U.loc[n]
        for f in sorted((X/'follow').glob('G'+n[-6:]+'-s9*.npz')):
            M=dict(np.load(f))
            t=M['t'];Y=M['Y'].astype(float)
            day=t.mean()
            delay=(r['last']+(day-r.day2)*(r['last']-r['first'])/(r.day2-r.day1))/(P*86400)
            ph=clock(t)
            u=np.arange(4097)/4096
            grid=np.arange(-.25,.25,.001)
            D=np.interp((ph[:,None]-grid)%1,u,v)
            D-=D.mean(0);D/=np.linalg.norm(D,axis=0)
            Y-=Y.mean(0)
            C=D.T@Y
            def diff(z):
                return (z-delay+.25)%.5-.25
            def pick(C):return diff(grid[C.argmax(axis=0)])
            h=pick(C)
            old=np.argmin(abs(grid));new=np.argmin(abs(diff(grid)))
            for length in [1.,2.]:
                blocks=np.unique(np.floor((t-t.min())/length),return_inverse=True)[1]
                val=[];win=[]
                for k in set(blocks):
                    b=blocks==k
                    H=C-D[b].T@Y[b]
                    H/=np.sqrt(1-np.sum(D[b]**2,axis=0))[:,None]
                    val.append(pick(H));win.append(H[new]>H[old])
                err=np.std(((np.array(val)-h+.25)%.5)-.25,axis=0)*np.sqrt(len(val)-1)
                for ap in range(4):
                    rows.append([n,f.stem.split('-')[1],day,ap,length,len(val),delay*P*86400,(delay+h[ap])*P*86400,h[ap]*P*86400,err[ap]*P*86400,np.sum(win,axis=0)[ap]])
    d=pd.DataFrame(rows,columns='name sector day aperture length blocks prediction measured diff jack wins'.split())
    d.to_csv('satellite_phase.csv',index=False,float_format='%.9g')
    print(d[(d.aperture==0)&(d.length==2)].round(1).to_string(index=False))
if __name__=='__main__':run()
