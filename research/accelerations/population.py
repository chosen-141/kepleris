"""Extend travel-time exclusion test to the selected 69. Keep skips and branch issues explicit."""
from travel import *
def survey(item):
    key=item[5]+('a' if 'ELL' in item else '')+item[-5:]
    r=clocks().loc[item];t=series(item)[0]
    windows=[(5250,6200),(7300,8650),(9800,10475)]
    counts=[sum((t>=l)&(t<u))for l,u in windows]
    out=dict(name=item,P=r.P7,pdot=r.pdot,n1=counts[0],n2=counts[1],n3=counts[2],status='thin')
    if min(counts)<60:return out
    vals=[];timings=[]
    for h in [8,12]:
        E=[marker(key,0,interval,h) for interval in windows]
        if any(x['hit'] or x['amplitude']<.35 or x['amplitude']>1.65 for x in E):out['status']='boundary';return out
        n=np.array([x['n']for x in E]);epochs=np.array([x['epoch']for x in E])
        error=max(x['se']for x in E)
        if not np.all(np.diff(n)>0) or error>.025*r.P7:out['status']='uncertain';return out
        timings.append(epochs)
        out['nominal'+str(h)]=minimum(epochs,n)
        out['noise'+str(h)]=error
        margins=[]
        for d1,d2 in itertools.product([-1,0,1],repeat=2):
            k=np.r_[0,np.cumsum(np.diff(n)+[d1,d2])]
            margins.append(minimum(epochs,k,max(3*error,r.P7*.005)))
        vals.append(min(margins))
    out['worst']=min(vals);out['status']='fit'
    return out
import itertools
if __name__=='__main__':
    frame=pd.DataFrame([survey(v)for v in clocks().index])
    frame.to_csv('population.csv',index=False,float_format='%.10g')
    print(frame.status.value_counts())
    print(frame.nlargest(10,'worst')[['name','pdot','worst']])
