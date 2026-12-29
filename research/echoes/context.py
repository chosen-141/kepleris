"""Separate the later literature checks from the frozen photometry sample."""
from prior import *
def record():
    rows=[]
    for k,url in query().items():
        if not (C/k).exists():continue
        raw=(C/k).read_bytes()
        resp=json.loads(raw) if raw.startswith(b'{') else {}
        for r in resp.get('results',[]) or [{}]:
            rows.append([k,hashlib.sha256(raw).hexdigest(),url,resp.get('meta',{}).get('count'),r.get('title'),r.get('doi')])
    pd.DataFrame(rows,columns='key sha256 url hits title doi'.split()).to_csv('history.csv',index=False)
if __name__=='__main__':record()
