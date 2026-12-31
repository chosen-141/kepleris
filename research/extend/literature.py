"""Look for the full timing tables beyond the printed excerpts."""
from references import *
import re
from pathlib import Path
import json
V=Path(os.environ['V'])
jobs=[]
for j,code in enumerate(['J/MNRAS/485/2562','J/MNRAS/509/246']):
    jobs.extend([(f'tables{j}','https://vizier.cds.unistra.fr/viz-bin/asu-tsv?'+urlencode({'-source':code,'-out.max':10000,'-out.all':1})),(f'read{j}','https://cdsarc.cds.unistra.fr/ftp/'+code+'/ReadMe')])
run(jobs,'supplements')
ids=['194940','280041','350456','306321','439454','439451','432922','001749','005881']
rows=[]
for p in sorted(V.glob('[0-9]*.txt')):
    text=p.read_text(errors='replace')
    rows.append([p.stem,len(text),*map(text.count,ids)])
save('text_search','paper characters '+' '.join('id'+n for n in ids),rows)
