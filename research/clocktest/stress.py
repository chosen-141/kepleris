"""Measure signed phase residuals and late period differences. Check adjacent half cycles."""
from validate import *
from scipy.optimize import minimize_scalar
from scipy.stats import binomtest
def robust():
    z=pd.read_csv('merger_full.csv')
    a=pd.read_csv('alternate.csv').query("band=='I' and season!=100")
    rows=[]
    for n,P,clock in models():
        x=z[z.name==n]
        b=a[(a.name==n)&(a.season>=0)]
        t,y,s,p,w=design(n,'I',clock)
        k=t<7400
        v=template(p[k],y[k],w[k],8)
        # Follow one peak continuously through later seasons while testing both eclipses.
        delta=np.unwrap(b.Fourier.values/P/86400,period=.5)*P*86400
        obs=x[x.season>=0]
        rate=np.polyfit(b.day,delta,1)[0]*P if len(b)>1 else np.nan
        earlier=x[(x.day>7400)&(x.day<8800)].residual
        q=x[x.day<7400].residual
        both=[]
        for h in [0,1]:
            yy=[]
            for (k,r),u in zip(b.iterrows(),delta):
                j=(np.floor((t-9600)/365.25)==r.season)&(np.cos(2*np.pi*(p-u/P/86400))*(-1)**h>=0)
                if j.sum()<18:continue
                shift,amp,sc,se=measure((p[j]-u/P/86400)%1,y[j],s[j],w[j],v,.08)
                yy.append(shift*P*86400+u)
            both.append(np.median(yy) if yy else np.nan)
        rows.append([n,len(obs),q.median(),earlier.median(),obs.residual.median(),abs(obs.residual).median(),abs(obs.tangent).median(),abs(obs.quadratic).median(),np.median(delta),rate,*both,delta[0],delta[-1],b.day.iloc[0],b.day.iloc[-1]])
    f=pd.DataFrame(rows,columns='name seasons early mid late mae tangent quadratic Fourier dP_sec primary secondary first last day1 day2'.split())
    f.to_csv('stress.csv',index=False,float_format='%.9g')
    print(f.drop(columns=['name']).median().round(2))
    print((f.iloc[:,2:]>0).sum())
    print((f.primary*f.secondary>0).sum(),sum((f.primary>0)&(f.secondary>0)),sum(f.late>f.mid),sum(f.mae<f.tangent),sum(f.mae<f.quadratic))
    print(f.nlargest(5,'mae')[['name','late','primary','secondary','first','last','dP_sec']].round(1))
    for k in [28,26]:print(k,binomtest(k,32).pvalue)
def labels():
    import older
    from stars import curve
    n='OGLE-BLG-ECL-314826'
    t,y,s=older.read(n) if (X/(n+'-III-I.gz')).exists() else curve(n,3)
    P,clock={k:(P,fn) for k,P,fn in models()}[n]
    u,m,e,p,w=design(n,'I',clock)
    a=u<7400;v=template(p[a],m[a],w[a],8)
    data=[]
    for r in pd.read_csv('cycle_audit.csv').iloc[:2].itertuples():
        a=abs(t-r.t)<180
        if not sum(a):continue
        for half in [0,.5]:
            y0=y[a]-np.median(y[a])
            h,amp,sc,se=measure(((t[a]-r.t)/P+half)%1,y0,s[a],1/(1+(s[a]/np.median(s[a]))**2),v,.05)
            data.append([r.t,sum(a),half,h*P*86400,amp,sc,se*P*86400])
    g=pd.DataFrame(data,columns='day n phase shift amp rms err'.split());print(g)
    g.to_csv('label_test.csv',index=False,float_format='%.8g')
if __name__=='__main__':robust();labels()
