"""Acquire historical Gaia DR3 time series for independent template checks."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import csv,math,hashlib,os,requests,sys,io
from urllib.parse import urlencode
W=Path(os.environ['W'])
def retrieve(key,url):
    p=W/key
    try:
        if not p.exists():
            r=requests.get(url,timeout=115)
            if r.status_code!=200 or b'source_id' not in r.content[:180]:return [key,url,r.status_code,0,'']
            p.write_bytes(r.content)
        b=p.read_bytes()
        return [key,url,200,len(b),hashlib.sha256(b).hexdigest()]
    except Exception as e:return [key,url,type(e).__name__,0,'']
def get(r):
    n=r['name']
    out=[];cand=[]
    ra,de=map(float,[r['ra'],r['dec']])
    for rad in [.002,.003]:
        query=f"SELECT TOP 60 source_id,ra,dec,phot_g_mean_mag,bp_rp,phot_variable_flag,has_epoch_photometry,ruwe FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{de},{rad})) ORDER BY phot_g_mean_mag"
        url='https://gea.esac.esa.int/tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query))
        j=retrieve(n+'-gaia'+str(rad),url)
        out.append(j)
        if not j[3]:continue
        for row in csv.DictReader((W/j[0]).open()):
            sep=3600*math.hypot((float(row['ra'])-ra)*math.cos(math.radians(de)),float(row['dec'])-de)
            cand.append([n,row['source_id'],sep,row['phot_g_mean_mag'],row['bp_rp'],row['has_epoch_photometry'],row['ruwe']])
        if cand:break
    cand=sorted(cand,key=lambda a:a[2])[:4]
    print(n,cand[:1],flush=True)
    for _,sid,sep,mag,col,ep,rw in cand:
        if ep.lower() not in ['true','1','t'] or sep>2:continue
        args=dict(ID='Gaia DR3 '+sid,RETRIEVAL_TYPE='EPOCH_PHOTOMETRY',FORMAT='csv',DATA_STRUCTURE='DATAMODEL_STANDARD',RELEASE='Gaia DR3',VALID_DATA='false')
        out.append(retrieve(sid+'-epoch','https://gea.esac.esa.int/data-server/data?'+urlencode(args)))
    return out,cand
def save(name,cols,rows):
    with open(name+'.csv','w')as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(cols.split());w.writerows(rows)
if __name__=='__main__':
    rows=[r for r in csv.DictReader(open('../next/all_fields.csv')) if r['name'].endswith(('116892','02454','05247','04686','07352','14013'))]
    with ThreadPoolExecutor(3)as pool:res=list(pool.map(get,rows))
    save('gaia_requests','key url status size sha256',[a for q,c in res for a in q])
    save('neighbours','name id sep G color epoch ruwe',[a for q,c in res for a in c])
