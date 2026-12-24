"""Create atlas data and an optional self-contained download."""
import argparse,json,re
from pathlib import Path
import pandas as pd
import numpy as np
from kepleris.preprocessing.curves import read,flatten,binflux
from kepleris.transits.boxes import phase,search

def plot_samples(path,row):
    _,(t,f,*_)=read(path)
    y=flatten(t,f)
    x,b=binflux(t,y)
    _,spec=search(x,b,3500)
    # Preserve the strongest BLS peak in each successive group of ten grid points.
    select=np.argmax(spec.power.reshape(-1,10),axis=1)+10*np.arange(350)
    power=[[round(spec.period[j],6),round(spec.power[j],3)] for j in select[::-1]]
    def points(time,width,mask,method):
        df=pd.DataFrame(dict(x=time,y=y))[mask].dropna()
        groups=df.groupby(np.floor(df.x/width))
        vals=groups.median() if method=='median' else groups.mean()
        return [[round(a,5),round(b,2)] for a,b in vals.values]
    u=phase(t,row.period,row.epoch)*24
    light=points(t,1/24,np.isfinite(y),'median')
    fold=points(u,5/60,abs(u)<row.duration*2,'mean')
    return dict(light=light,fold=fold,power=power)

def standalone(path):
    data={p.name:json.loads(p.read_text()) for p in Path('docs').glob('*.json')}
    js=Path('docs/atlas.js').read_text()
    js=re.sub(r'async function read\(path\).*?\n}', 'async function read(path) {return embedded[path]}', js,flags=re.S)
    html=Path('docs/index.html').read_text().replace('<link rel="stylesheet" href="style.css">','<style>'+Path('docs/style.css').read_text()+'</style>')
    html=re.sub(r'<script src="[^"]+" defer></script>','',html)
    code='const embedded='+json.dumps(data,separators=(',',':')).replace('<',r'\u003c')+';\n'
    code+='for(const a of document.querySelectorAll("a[download]")){const name=a.getAttribute("href");if(embedded[name]){a.download=name;a.href=URL.createObjectURL(new Blob([JSON.stringify(embedded[name])],{type:"application/json"}))}}\n'
    code+=js+';\n'+Path('docs/eclipse.js').read_text()
    path.write_text(html.replace('</body>','<script>'+code+'</script></body>'))

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--offline',type=Path)
    args=p.parse_args()
    files=pd.read_csv('results/products.csv')
    checks=pd.read_csv('results/tess_checks.csv')
    data=pd.read_csv('candidates/catalogue.csv')
    tess=data[data.id.str.startswith('TIC')].merge(checks[['id','score']],on='id').merge(files[['file','id']],on='id')
    withheld=['TIC 92631388','TIC 38508792','TIC 469882717']
    available=tess[~tess.id.isin(withheld)]
    subset=pd.concat([available.nlargest(8,'snr'),available.nlargest(6,'score'),
                      available[available.id=='TIC 271891181']]).drop_duplicates('id')
    targets=[]
    for row in subset.itertuples():
        info={k:getattr(row,k) for k in ['id','period','epoch','duration','depth','snr','score']}
        notes='Review flags include '+str(row.flags)+'. No planet claim.'
        status='Withheld'
        if row.id=='TIC 271891181':
            notes='The isolated brightening at BTJD 1329.706 is a separate event. This trial period has weak peak contrast.'
            status='Flare-like event'
        elif row.id=='TIC 31870361':
            notes='The trial period is almost 13 times the strongest Lomb–Scargle period. Stellar oscillations can mimic recurring dips.'
            status='Likely alias'
        elif row.id=='TIC 89004350':
            notes='The apparent dip is near a data boundary and lacks support in the uncorrected aperture flux.'
            status='Reduction sensitive'
        elif row.id=='TIC 271900941':
            notes='Broad minima and secondary dimming suggest binary or stellar variability. The plotted S/N assumes white noise.'
            status='Secondary dip'
        elif row.flags!=row.flags:
            notes='This signal requires harmonic, pixel and catalogue checks.'
        link='https://github.com/chosen-141/kepleris/blob/main/'
        target='candidates/TIC271891181.md' if row.id=='TIC 271891181' else 'results/tess_checks.csv'
        targets.append(dict(**info,sector=1,status=status,notes=notes,evidence=link+target,**plot_samples(args.root/'data'/row.file,row)))
    inj=pd.read_csv('results/injections.csv')
    focus=pd.read_csv('research/focus/inputs.csv')
    focus=focus[focus.filename.str.endswith('lc.fits')]
    stats=dict(curves=len(files)+len(focus),stars=len(tess)+focus.filename.str.split('-').str[2].nunique(),
               injections=len(inj),screened=json.loads(Path('research/catalog_metrics.json').read_text())['unique_kics'],confirmed=0)
    methods=[('Global median','global'),('0.6-day median','median'),('Two windows','ensemble')]
    payload=dict(summary=stats,targets=targets,benchmarks=[dict(method=n,trials=len(inj),recovered=int(inj[k+'_ok'].sum())) for n,k in methods])
    Path('docs/data.json').write_text(json.dumps(payload,separators=(',',':'),allow_nan=False)+'\n')
    print(stats,len(targets))
    if args.offline:
        standalone(args.offline)
if __name__=='__main__':
    main()
