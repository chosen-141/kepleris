"""Quantify stability outside the first two hundred stars, on the same date split."""
from predict import fit,shape,np,pd,W,prediction,binomtest
from stars import curve
def evaluate(n,r):
    t,m,s=curve(n,4)
    a=t<9400
    late=(t>=9400)&(s<3*np.median(s[a])+.01)
    if late.sum()<40:return
    data=t[a],m[a],s[a];u=t[late];y=m[late]
    linear=prediction(r,data,True)(u)
    info,(x,p,model,err,_,w)=fit(*data,r.P,r.E,[r.linear,r.quad])
    X=shape((p-info['a']*x-info['b']*x*x)%1)
    coef=np.linalg.lstsq(X*np.sqrt(w[:,None]),np.sqrt(w)*m[a],rcond=None)[0]
    h=(u-info['time'])/info['scale']
    p0=(u-r.E)/r.P-info['a']*h
    quad=shape((p0-info['b']*h*h)%1)@coef
    # Hold the instantaneous period at the final training date constant.
    tangent=shape((p0-info['b']*(2*h-1))%1)@coef
    result=[n,int(n[-6:])//10000,r.P,r.score,a.sum(),late.sum(),t[a].max(),min(u),u.max()]
    for g in [linear,quad,tangent,(quad+linear)/2]:
        result.extend([np.median(abs(y-g)),np.sqrt(np.mean((y-g)**2))])
    return result
if __name__=='__main__':
    a=pd.read_csv(W/'ranked.csv',index_col=0)
    pilot=set(pd.read_csv('early_sample.csv').name)
    rows=[]
    for i,(n,r) in enumerate(a.iterrows()):
        if n in pilot:continue
        x=evaluate(n,r)
        if x:rows.append(x)
        if i%500==0:print(i,len(rows),flush=True)
    d=pd.DataFrame(rows,columns='name block P score train test last start stop linear rms_linear quad rms_quad tangent rms_tangent mix rms_mix'.split())
    for k in range(0,len(d),500):d.iloc[k:k+500].to_csv(f'future_{k//500}.csv',index=False,float_format='%.8g')
    print(len(d),d.test.sum())
    for label in ['quad','tangent','mix','rms_quad','rms_tangent','rms_mix']:
        x=d[label];y=d['rms_linear'if label.startswith('rms')else 'linear']
        print(label,len(x),sum(x<y),x.median(),y.median(),binomtest(sum(x<y),len(x)).pvalue,flush=True)
