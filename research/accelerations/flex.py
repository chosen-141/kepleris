"""Curved phenomenological timing controls at OGLE-LMC-ECL-14013."""
from orbit14013 import *
def run():
    t,y,s,h=data();x=(t-6000)/365.25
    R=catalog().loc[NAME];u=((t-R.E)/R.P)%1
    phase=delta(u)
    train=(h<2)&(t<9000)
    d=pd.read_csv('sparse_times.csv')
    a=d[(d.name==NAME)&(d.k==2)&d.good&~d.block.str.startswith('4V')]
    out=[]
    for degree in (2,3):
        for k in (2,3):
            n=degree+1
            seed=np.r_[np.polyfit((a.t-6000)/365.25,a.p,degree),np.polyfit((a.t-6000)/365.25,a.q,degree),.019,.030,.27,.13,0.,0.]
            def flux(z):
                p,q=np.polyval(z[:n],x),np.polyval(z[n:2*n],x)
                A,B=z[-4:-2]
                return A*np.exp(-.5*abs(delta(u-p)/z[-6])**k)+B*np.exp(-.5*abs(delta(u-q)/z[-5])**k)
            def cost(z):return ((flux(z)+np.where(h==0,z[-2],z[-1])-y)/np.hypot(s,.012))[train]
            m=least_squares(cost,seed,loss='soft_l1',f_scale=2,x_scale='jac')
            z=m.x;pred=flux(z)
            for tag,j in [('train',train),('V',h==2),('late',(h==1)&(t>=9000))]:
                for outside in (0,1):
                    i=j&(abs(phase)>.14 if outside else True)
                    out.append(dict(degree=degree,k=k,group=tag,outside=outside,n=i.sum(),success=m.success,cost=m.cost,rms=np.std(y[i]-pred[i]),cor=np.corrcoef(y[i],pred[i])[0,1],coefficients=' '.join('%.10g'%p for p in z)))
    r=pd.DataFrame(out);r.to_csv('flex.csv',index=False)
    print(r[r.group=='late'].drop(columns='coefficients').round(5).to_string(index=False))
if __name__=='__main__':run()
