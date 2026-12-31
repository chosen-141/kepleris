"""Per-eclipse phases relative to a local constant period within each arc. Reject short lever arms."""
from validate import *
def process():
    out=[]
    for n,P,clock in models():
        t,y,s=read(n)
        k=(abs(y-np.median(y))<1)&(s<3*np.median(s)+.01)
        t,y,s=t[k],y[k],s[k]
        w=1/(1+(s/np.median(s))**2)
        p=clock(t)
        for i,(a,b) in enumerate([(7400,9000),(9600,11000)]):
            ok=(t>=a)&(t<b)
            if sum(ok)<50:continue
            mid=t[ok].mean()
            phase=((t-mid)/P+clock(np.array([mid]))[0])%1
            v=template(phase[ok],y[ok]-np.median(y[ok]),w[ok],6)
            season=np.floor((t-9600)/365.25)
            for h in [0,1]:
                for j in sorted(set(season[ok])):
                    m=ok&(season==j)&(np.cos(2*np.pi*phase)*(-1)**h>0)
                    if m.sum()<17:continue
                    z,amp,sc,se=measure(phase[m],y[m],s[m],w[m],v,.12)
                    if abs(z)>.11 or se>.04 or amp<.35:continue
                    out.append([n,i,h,j,np.mean(t[m]),m.sum(),P,z*P*86400,se*P*86400,amp])
    d=pd.DataFrame(out,columns='name arc half season day count P phase err amp'.split())
    d.to_csv('sides.csv',index=False,float_format='%.9g')
    rows=[]
    for (n,h),g in d.groupby(['name','half']):
        slopes=[]
        for i in [0,1]:
            a=g[g.arc==i]
            if len(a)<2 or np.ptp(a.day.values)<260:break
            slopes.append(np.polyfit(a.day,a.phase,1,w=1/np.hypot(a.err,a.err.median()))[0]*a.P.iloc[0])
        if len(slopes)==2:rows.append([n,h,*slopes,slopes[1]-slopes[0]])
    g=pd.DataFrame(rows,columns='name half middle late change'.split())
    g.to_csv('slopes.csv',index=False,float_format='%.8g')
    print(g.pivot(index='name',columns='half',values='change').dropna().sort_values(0,ascending=False).round(3).head(11))
if __name__=='__main__':process()
