"""Read Gaia DR3 field and variability records. Cache raw text only under W."""
import csv,hashlib,os,requests
from pathlib import Path
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
W=Path(os.environ.get('W','/tmp/gd-sourcecheck'))
W.mkdir(exist_ok=True,parents=True)
sources={'1749':'5241466285787840000','5881':'5338024091285607168','near':'5338024091285604480'}
def get(job):
    key,url=job
    p=W/key
    if p.exists(): b=p.read_bytes()
    else:
        try:
            r=requests.get(url,timeout=110)
            if r.status_code!=200 or r.content[:80].lower().find(b'<html')>=0:
                print(key,r.status_code,r.content[1050:1280],flush=True)
                return [key,url,r.status_code,0,'']
            b=r.content
            if len(b)>10_000_000:return [key,url,'large',len(b),'']
            p.write_bytes(b)
        except Exception as e:
            print(key,str(e)[:100],flush=True);return [key,url,0,0,'']
    print(key,len(b),b[:60],flush=True)
    return [key,url,200,len(b),hashlib.sha256(b).hexdigest()]
def run(jobs,tag):
    with ThreadPoolExecutor(3) as pool:
        out=list(pool.map(get,jobs))
    with open(tag+'.csv','w')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['key','url','http_status','bytes','sha256'])
        w.writerows(out)
def gaia(q):
    return 'https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
def jobs():
    urls=[]
    for k,v in sources.items():
        urls.append((k+'epoch','https://gea.esac.esa.int/data-server/data?ID=Gaia+DR3+'+v+'&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&FORMAT=CSV&DATA_STRUCTURE=COMBINED'))
        urls.append((k+'epoch2','https://gea.esac.esa.int/data-server/data?ID='+v+'&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&FORMAT=CSV&DATA_STRUCTURE=COMBINED&RELEASE=Gaia+DR3'))
        urls.append((k+'eb',gaia('SELECT * FROM gaiadr3.vari_eclipsing_binary WHERE source_id='+v)))
        urls.append((k+'epoch3','https://gea.esac.esa.int/data-server/data?ID=Gaia+DR3+'+v+'&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&FORMAT=csv&DATA_STRUCTURE=INDIVIDUAL&RELEASE=Gaia+DR3'))
    for k,t in [('veb','vari_eclipsing_binary'),('gaia','gaia_source'),('summary','vari_summary'),('rr','vari_rrlyrae'),('var','vari_classifier_result'),('nss','nss_two_body_orbit')]:
        urls.append((k,gaia('SELECT * FROM gaiadr3.'+t+' WHERE source_id IN ('+','.join(sources.values())+')')))
    return urls
if __name__=='__main__':run(jobs(),'gaia_sources')
