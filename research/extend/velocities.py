"""Differentiate only the light-time term. Forecast systemic velocities, not component velocities."""
from orbits import D,pd,np,model,basis
import datetime
def run():
    a=pd.read_csv('blg3_top.csv',index_col=0)
    rows=[]
    for n,p0 in [('OGLE-BLG-ECL-194940',5.91),('OGLE-BLG-ECL-280041',8.84)]:
        d=D[(D.name==n)&(D.error<.02)&(D.era!='4V')].sort_values('day')
        t=np.array([1545.+(datetime.date(y,7,1)-datetime.date(2000,1,1)).days for y in range(2027,2034)])
        P=a.loc[n,'P']
        for degree in [1,2]:
            for ecc in [True,False]:
                info,fn,z=model(d,p0,degree,ecc,return_coeff=True)
                v=lambda x:fn(x)-np.vander((x-6000)/365.25,degree+1,increasing=True)@z[:degree+1]
                rv=299792.458*P*(v(t+.05)-v(t-.05))/.1
                sec=fn(t)*P*86400
                K=2*np.pi*P*info[2]*299792.458/(info[0]*365.25*np.sqrt(1-info[1]**2))
                for j in range(len(t)):
                    rows.append([n,degree,ecc,2027+j,t[j],sec[j]/60,rv[j],K])
    q=pd.DataFrame(rows,columns='name degree eccentric july day shift_min rv_kms K_kms'.split())
    q.to_csv('velocities.csv',index=False,float_format='%.9g')
    print(q.groupby(['name','july']).rv_kms.agg(['min','max']).round(2))
if __name__=='__main__':run()
