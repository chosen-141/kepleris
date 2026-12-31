"""Archive metadata queries and exact-ID searches. Search counts include query echoes."""
from sources import run
from urllib.parse import urlencode
jobs=[]
for i,term in enumerate(['"OGLE-BLG-ECL-200302"','"OGLE-BLG-ECL-280041"','"OGLE-BLG-ECL-194940"','"OGLE" AND all:"eclipse timing"','"OGLE" AND all:"light travel time"']):
    jobs.append(('arxiv'+str(i),'https://export.arxiv.org/api/query?'+urlencode(dict(search_query='all:'+term,max_results=50,sortBy='submittedDate',sortOrder='descending'))))
    if i<3:
        jobs.append(('work'+str(i),'https://api.crossref.org/works?'+urlencode({'query.bibliographic':term,'rows':20,'select':'DOI,title,published'})))
        jobs.append(('simbad'+str(i),'https://simbad.cds.unistra.fr/simbad/sim-id?'+urlencode({'Ident':term.strip('"'),'output.format':'ASCII'})))
run(jobs,'bibliography')
