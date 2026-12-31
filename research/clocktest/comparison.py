"""Follow the 100 fastest period increases and decreases in Hong 2022 table 2, excluding Hong 2024."""
from fetch import *
def controls():
    rows=[]
    for l in (X/'ajac4e98t2_mrt.txt').read_text().splitlines():
        if not l.startswith('ECL-'):continue
        rows.append(['OGLE-BLG-'+l[:10],float(l[50:59]),float(l[70:83])-2450000,float(l[91:99]),float(l[100:108])])
    a=pd.DataFrame(rows,columns='name P E rate uncertainty'.split())
    assert len(a)==13716
    b=a[~a.name.isin(pd.read_csv('merger_input.csv').name)]
    return pd.concat([b.nsmallest(100,'rate'),b.nlargest(100,'rate')]).set_index('name')
if __name__=='__main__':
    c=controls()
    print(c.describe(),flush=True)
    download(c.index.tolist(),'control_input')
