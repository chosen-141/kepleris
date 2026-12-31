"""Published and repeat signals. Numbers in Zasche et al. 2019 are five-digit IDs."""
import pandas as pd,numpy as np,re
from stars import V
def run():
    ids=[]
    for l in (V/'1910.07108.txt').read_text().splitlines():
        match=re.search(r'OGLE GD-ECL-(\d{5}).*?\s(\d+\.\d{5,})\s+(\d+\.\d{5,})',l)
        if match:
            n,p,q=match.groups()
            ids.append(['OGLE-GD-ECL-0'+n,float(p),float(q)])
    r=pd.DataFrame(ids,columns='name paperA paperB'.split()).set_index('name')
    d=pd.read_csv('second.csv',index_col=0)
    m=pd.read_csv('diskchecks.csv',index_col=0)
    q=r.join(d[['f','g4','remark']]).join(m[['best','median','sectors']])
    q['currentA']=1/q.f;q['rawB']=2/q.g4;q['trialB']=2/q.best
    q.to_csv('known.csv',float_format='%.8g')
    print(q[['paperA','paperB','currentA','trialB','remark']].round(6).to_string())
if __name__=='__main__':run()
