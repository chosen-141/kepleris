from sources import run
from urllib.parse import urlencode
ids=['314826','218952','151250','224851','264774','218355','169991','200302','194940']
jobs=[]
for i,t in enumerate(['"OGLE-BLG-ECL-'+n+'"' for n in ids]+['"Galactic bulge" AND all:"contact binaries"','"KMTNet" AND all:"merger"','"OGLE" AND all:"period variations"','"OGLE" AND all:"red novae"']):
    jobs.append(('new'+str(i),'https://export.arxiv.org/api/query?'+urlencode(dict(search_query='all:'+t,max_results=100,sortBy='submittedDate',sortOrder='descending'))))
    if i<len(ids):jobs.append(('oa'+str(i),'https://api.openalex.org/works?'+urlencode({'search':t,'per_page':10,'select':'title,doi,publication_year'})))
run(jobs,'updated')
