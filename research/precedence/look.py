"""Literature and catalogue queries against the two highest-priority clocks."""
import csv,requests,hashlib,urllib.parse,json,re,os
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
def qs(d):return urllib.parse.urlencode(d)
def tap(base,cmd):return base+'?'+qs(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=cmd))
def jobs():
 for tag,ra,dec,sid,aliases in [
 ('SMC-03437',14.125333,-72.048833,'4689067276019771392',['OGLE-SMC-ECL-3437','SMC-ECL-3437','SMC108.6.35219','SMC719.26.616','00563008-7202558','0.6990317']),
 ('LMC-20642',84.233583,-69.552389,'4657654817218732672',['OGLE-LMC-ECL-20642','LMC176.5.42365','LMC516.27.75','05365606-6933086','1.3441924','81.9126.80'])]:
  for i,token in enumerate([sid]+aliases):
   yield tag,'oa'+str(i),token,'https://api.openalex.org/works?'+qs({'search':'"'+token+'"','per_page':10,'select':'title,doi,publication_year'})
   yield tag,'ax'+str(i),token,'https://export.arxiv.org/api/query?'+qs({'search_query':'all:"'+token+'"','max_results':10})
  for short,table,fields in [('eb','vari_eclipsing_binary','source_id,frequency,model_type'),('nss','nss_two_body_orbit','source_id,period,nss_solution_type'),('xp','gaia_source','source_id,ra,dec,phot_g_mean_mag,non_single_star,has_rvs,has_xp_continuous,has_xp_sampled,has_epoch_photometry'),('tm','tmass_psc_xsc_best_neighbour','source_id,original_ext_source_id,angular_distance')]:
   yield tag,short,sid,tap('https://gea.esac.esa.int/tap-server/tap/sync',f'SELECT {fields} FROM gaiadr3.{table} WHERE source_id={sid}')
  for i,url in enumerate(['https://simbad.cds.unistra.fr/simbad/sim-tap/sync','https://simbad.harvard.edu/simbad/sim-tap/sync']):
   yield tag,'simbad'+str(i),sid,tap(url,f"SELECT TOP 30 main_id,ra,dec,otype,nbref FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.001))")
  for i,table in enumerate(['B/vsx/vsx','II/366/catalog','I/358/veb','IV/39/tic82']):
   yield tag,'viz'+str(i),sid,'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+qs({'-c':f'{ra} {dec}','-c.rs':3,'-source':table,'-out.max':8})
  for token in ['Gaia DR3 '+sid,aliases[0]]:
   yield tag,'sesame',token,'https://cds.unistra.fr/cgi-bin/nph-sesame/-oxpI/SNV?'+urllib.parse.quote(token)
def lookup(job):
 tag,key,token,url=job
 try:
  r=requests.get(url,timeout=12)
  status=r.status_code;size=len(r.content);digest=hashlib.sha256(r.content).hexdigest()
  text=r.content.decode(errors='replace')
  items=[]
  if status==200:
   if key.startswith('oa'):items=[str(x['title'])+' '+str(x['doi']) for x in json.loads(text)['results']]
   elif key.startswith('ax'):items=[x.findtext('{*}title','').strip()+' '+x.findtext('{*}id','') for x in ET.fromstring(text).findall('{*}entry')]
   elif key=='sesame':items=[x.text for x in ET.fromstring(text).iter() if x.tag in ['oname','alias','jpos','otype']]
   elif key.startswith('viz'):items=[s for s in text.splitlines() if s and not s.startswith('#') and not s.startswith('-' * 5)][:10]
   elif '<html' not in text.lower():items=text.splitlines()[:8]
 except Exception as e:
  return [tag,key,token,url,'error',0,'','',type(e).__name__]
 return [tag,key,token,url,status,size,digest,len(items),' | '.join(' '.join(str(x).split())for x in items)[:1500]]
if __name__=='__main__':
 with open('requests.csv','w',newline='')as f,ThreadPoolExecutor(4)as pool:
  w=csv.writer(f,lineterminator='\n')
  w.writerow(['field','service','token','url','status','bytes','sha256','items','summary'])
  for row in pool.map(lookup,jobs()):
   w.writerow(row);f.flush()
