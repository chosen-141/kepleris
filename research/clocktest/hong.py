"""Parse machine-readable Hong et al. (2022) Table 3."""
from fetch import *
from stars import cat
def table():
    rows=[]
    for l in (X/'ajac4e98t3_mrt.txt').read_text().splitlines():
        if l.startswith('ECL-'):rows.append(['OGLE-BLG-'+l[:10],float(l[48:57]),float(l[88:92]),float(l[93:96])])
    q=pd.DataFrame(rows,columns=['name','original','years','unc']).set_index('name').join(cat('blg'))
    assert len(q)==307 and not q.index.duplicated().any()
    return q
if __name__=='__main__':
    q=table()
    print(len(q),abs(q.original/q.P-1).describe(),flush=True)
    download(q.index.tolist(),'hong_input')
