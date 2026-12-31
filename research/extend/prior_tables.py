"""Query the VizieR table index for the two journal references."""
from references import *
q="SELECT table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE '%MNRAS/485/2562%' OR table_name LIKE '%MNRAS/509/246%'"
jobs=[('published_tables','https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)))]
for i,doi in enumerate(['10.1093/mnras/stz592','10.1093/mnras/stab2931']):
    jobs.append(('edition'+str(i),'https://doi.org/'+doi))
run(jobs,'editions')
