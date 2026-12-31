from sources import run
from urllib.parse import urlencode
jobs=[]
for j,t in enumerate(['"81.9126.80"','"24.3338.31"','"LMC-20642"','"LMC-05057"','"LMC-ECL-20642"','"LMC-ECL-05057"','"SMC-ECL-2828"','"OGLE-BLG-ECL-314826"','"OGLE-BLG-ECL-218952"']):
    jobs.append(('altOA'+str(j),'https://api.openalex.org/works?'+urlencode({'search':t,'per_page':15,'select':'title,doi,publication_year'})))
    jobs.append(('altAx'+str(j),'https://export.arxiv.org/api/query?'+urlencode({'search_query':'all:'+t,'max_results':30})))
    jobs.append(('altSimbad'+str(j),'https://simbad.cds.unistra.fr/simbad/sim-id?'+urlencode({'Ident':('MACHO ' if j<2 else '')+t.strip('"'),'output.format':'ASCII'})))
run(jobs,'alias_lit')
