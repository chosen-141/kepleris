"""Sequential retry of rate-limited OpenAlex queries."""
from look import csv,lookup
import time
with open('requests.csv') as f, open('retried.csv','w',newline='')as g:
 a=csv.DictReader(f);w=csv.writer(g,lineterminator='\n');w.writerow(a.fieldnames)
 for row in a:
  if row['status']=='429' and row['service'].startswith('oa'):
   time.sleep(2)
   w.writerow(lookup([row[k]for k in ['field','service','token','url']]))
   g.flush()
