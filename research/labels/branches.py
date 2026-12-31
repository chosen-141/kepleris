"""Check all nine choices for the two flagged rows and omission controls."""
from lattice import joint,data,np,csv
def run():
    r,t,x,a,b=np.array(data(4)['ECL-314826']).T
    rows=[]
    for first in [-.5,0.,.5,None]:
        for second in [-.5,0.,.5,None]:
            q=np.array([first is not None,second is not None]+[True]*(len(r)-2))
            z=x.copy();z[:2]+=[first or 0.,second or 0.]
            v=joint(z[q],t[q],a[q],b[q],4)
            rows.append([first,second,sum(q),round(v,7)])
    with open('branches.csv','w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['shift240','shift241','n','joint_factor']);w.writerows(rows)
if __name__=='__main__':run()
