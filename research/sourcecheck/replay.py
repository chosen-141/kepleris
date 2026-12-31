"""Fetch only used Gaia products and verify their recorded archived checksums."""
from retrieve import get,ThreadPoolExecutor,W,csv
def run():
    required={'5881eb','veb','summary','1749dr0.004','5881dr0.004','1749std0','5881std0','nearstd0'}
    rows=[]
    for name in ['gaia','epoch','cone']:
        with open(name+'_sources.csv')as f:
            rows.extend(q for q in csv.DictReader(f) if q['key']in required)
    assert {r['key']for r in rows}==required
    with ThreadPoolExecutor(3)as pool:
        fetched=list(pool.map(get,[(r['key'],r['url'])for r in rows]))
    for x,y in zip(rows,fetched):
        if not y[-1] or x['sha256']!=y[-1]:raise ValueError('Check archived contents for '+x['key'])
    print('Eight products match the archived checksums.')
if __name__=='__main__':run()
