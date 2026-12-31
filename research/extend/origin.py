"""Gaia cross-checks for the first 24 Fourier residual fields and close pairs."""
from gaia import *
import pandas as pd
from stars import extra
a=pd.read_csv('residual.csv').head(24).name.tolist()
b=pd.read_csv('overlap.csv').name.tolist()
names=list(dict.fromkeys(a+b))
rows=extra('gd',set(names)).loc[names].reset_index().to_dict('records')
res=[]
for i,r in enumerate(rows):
    res.append(get(r))
    save('origin_requests','key url status size sha256',[a for q,c in res for a in q])
    save('origin_near','name id sep G color epoch ruwe',[a for q,c in res for a in c])
    if len(res)>=3 and all(not c for q,c in res[-3:]):break
