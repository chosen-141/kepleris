from reduce import *
import hashlib
def check():
    rows=[];inputs=[]
    for n in names:
        for p in sorted(V.glob(n+'-s*.fits')):
            with fits.open(p)as h:
                y=h[1].data['FLUX']
                rows.append(dict(target=n,sector=int(h[0].header['SECTOR']),n=len(y),center=np.nanmedian(y[:,4,4]),field=np.nanmedian(y),err=np.nanmedian(h[1].data['FLUX_ERR'])))
    u=pd.DataFrame(rows)
    u['usable']=(u.center>1)&(u.field>1)&(u.err>.1)
    print(u[~u.usable].to_string(index=False),flush=True)
    print(u.groupby('target').agg({'n':'sum','usable':'sum'}),flush=True)
    u.to_csv('quality.csv',index=False)
    data=[]
    for f in ('used.tsv','input.tsv'):
        for line in (V/f).read_text().splitlines():
            k,url,m,h=line.split('\t')
            if f=='used.tsv' and (V/k).exists() and not k.startswith('S'):assert hashlib.sha256((V/k).read_bytes()).hexdigest()==h
            data.append((k,url,m,h))
    pd.DataFrame(sorted(data),columns=['file','url','bytes','sha256']).to_csv('inputs.csv',index=False)
if __name__=='__main__':check()
