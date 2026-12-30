"""Retrieve Gaia comparison sources, SIMBAD cone results, and target literature queries."""
from common import *
from literature import run
import time,requests,hashlib
from urllib.parse import urlencode
def code(v):
    return 'OGLE-'+v[0]+'MC-'+('ELL-' if v[1]=='a' else 'ECL-')+v[-5:]
def namelist():
    return [code(v) for v in 'S09446 L45447 L30241 L28913 S09803 L21066 S09564 L30421 L14016 S06703 L36356 L08694 L06746 L14125 L19942 L19896 La03995 L15866 L22425 L04559 L17185 La02209'.split()]
def req(key,url):
    path=C/key
    if path.exists():return True
    try:
        r=requests.get(url,timeout=25)
        print(key,r.status_code,len(r.content),flush=True)
        if r.ok and not r.content.lstrip().startswith(b'<') and r.content:
            path.write_bytes(r.content)
            with open(C/'fetched.tsv','a')as h:print(key,url,hashlib.sha256(r.content).hexdigest(),sep='\t',file=h)
            return True
    except Exception as e:print(key,str(e)[:50])
    return False
def probe(group,names):
    misses=0
    for name in names:
        a=catalog().loc[name]
        pos=f"{a.ra:.7f} {a.dec:+.7f}"
        if group=='g':
            url='https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-source':'I/355/gaiadr3','-c':pos,'-c.rs':12,'-out':'_r,Source,RA_ICRS,DE_ICRS,Plx,e_Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,VarFlag','-sort':'_r'})
        elif group=='s':
            url='https://simbad.cds.unistra.fr/simbad/sim-coo?'+urlencode({'Coord':pos,'Radius':12,'Radius.unit':'arcsec','output.format':'ASCII'})
        elif group=='v':
            url='https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-c':pos,'-c.rs':2,'-out.max':20,'-out.add':'_r'})
        else:raise ValueError(group)
        if not (C/(group+name)).exists():
            misses=0 if req(group+name,url) else misses+1
            if misses>=2:break
            time.sleep(1.)
if __name__=='__main__':
    names=namelist()
    for arg in sys.argv[1:]:
        if arg=='literature':
            run(['"'+x+'"' for x in names]+['"SMC_SC5_271080"','"SMC100.2.40350"','"LMC109.8.1081"','"LMC113.5.19376"','"OGLE" "Magellanic" "period decreases" 2026','"OGLE-SMC-ECL" "merger"','"OGLE-LMC-ECL" "orbital period changes"'],'objects')
        else:probe(arg,names)
