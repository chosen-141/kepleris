"""Search the published archives for prior identifications and results."""
from references import *
jobs=[('triples','https://api.crossref.org/works?'+urlencode({'query.author':'Hajdu','query.title':'OGLE triples eclipsing','rows':10,'select':'DOI,title,page,volume'})),('ogletiming','https://export.arxiv.org/api/query?'+urlencode({'search_query':'all:OGLE AND au:Hajdu','max_results':30}))]
for key in ['194940','280041']:
    jobs.append((key+'exact','https://api.openalex.org/works?'+urlencode({'search':'"OGLE-BLG-ECL-'+key+'"','per_page':10})))
run(jobs,'prior')
