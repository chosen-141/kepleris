"""Download raw provenance inputs. Store catalogues and only the matched MACHO rows."""
from stream import H,base,warsaw,cut,ThreadPoolExecutor
import requests,hashlib,csv
def fetch(item):
    name,url=item
    p=H/name
    if not p.exists():
        r=requests.get(url,timeout=150)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p,url
def run():
    files=[('m'+str(k)+'.gz',base+f'macho_stars/DumpStar_{k}.txt.gz')for k in [206,212,3,23]]
    files.extend([('macho',base),('mf',base+'Macho_fields.html'),('mt','https://machotap.asvo.nci.org.au/ncitap/tap/tables'),('sctable',warsaw+'E.table'),('scread',warsaw+'README')])
    for band in ('Idia','I','B','V'):
        suffix='.dat'+(''if band=='Idia'else'.gz')
        files.append((band+suffix,warsaw+'smc_sc6/phot/'+band+'/OGLE005228.46-731846.7'+suffix))
    with ThreadPoolExecutor(3)as pool:
        records=list(pool.map(fetch,files))
        records+=list(pool.map(cut,['23.4150.200','3.6849.373','212.16132.4864']))
    with open('history_sources.csv','w',newline='') as o:
        w=csv.writer(o,lineterminator='\n')
        w.writerow(['file','type','bytes','sha256','url'])
        for p,url in records:
            w.writerow([p.name,'selected raw rows'if p.suffix=='.txt'else'download',p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest(),url])
if __name__=='__main__':run()
