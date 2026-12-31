"""Look for another public representation of the same timing entries."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv,requests,hashlib
urls={
'v1':'https://content.cld.iop.org/journals/1538-3881/167/1/18/revision1/ajad10aat4_mrt.txt',
'supp':'https://iopscience.iop.org/1538-3881/167/1/18/suppdata/ajad10aat4_mrt.txt',
'cds':'https://cdsarc.cds.unistra.fr/ftp/J/AJ/167/18/table4.dat',
'viz':'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/AJ/167/18/table4&-out.max=400',
'cdsalt':'https://cdsarc.cds.unistra.fr/ftp/J/AJ/167/18/table4.dat.gz',
}
def check(item):
    key,url=item
    try:
        with requests.get(url,timeout=18,stream=True)as r:
            if r.status_code!=200:return [key,url,r.status_code,0,'','','']
            raw=r.raw.read(240000,decode_content=True)
            if raw.startswith(b'\x1f\x8b'):
                import gzip
                raw=gzip.decompress(raw)
            rows=[x for x in raw.decode(errors='replace').splitlines()if '314826' in x and ('2453.8304'in x or '3184.9741'in x)]
            return [key,url,r.status_code,len(raw),hashlib.sha256(raw).hexdigest(),len(rows),' | '.join(s[:100]for s in rows[:2]).rstrip()]
    except Exception as e:return [key,url,type(e).__name__,0,'','','']
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:
        rows=list(pool.map(check,urls.items()))
    with open('alternate.csv','w')as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow('source url status bytes sha256 matching_rows text'.split())
        w.writerows(rows)
