from sources import run
from urllib.parse import urlencode
import pandas as pd
q=pd.read_csv('cloud_test.csv')
names=q[(q.wave4V<.95*q.linear4V)&(q.wave3I<.95*q.linear3I)].name.tolist()
jobs=[]
for j,term in enumerate(['"'+n+'"' for n in names]+['"Magellanic" AND all:"triple systems"','"Magellanic" AND all:"eclipse timing"','"Magellanic" AND all:"light-time"','"Magellanic" AND all:"third bodies"','"Magellanic" AND all:"period variations"','"Magellanic" AND au:Zasche']):
    jobs.append(('mc'+str(j),'https://export.arxiv.org/api/query?'+urlencode(dict(search_query='all:'+term,max_results=100,sortBy='submittedDate',sortOrder='descending'))))
    if j<10:jobs.append(('amc'+str(j),'https://api.openalex.org/works?'+urlencode({'search':term,'per_page':15,'select':'title,doi,publication_year'})))
run(jobs,'cloud_lit')
