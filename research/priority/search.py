"""Supporting bibliographic screen. Results from APIs can change over time."""
from prior import D
import subprocess,re,json,time,hashlib,requests
import xml.etree.ElementTree as ET
from pathlib import Path
rows=[]
terms=r'(?:SMC[- ]ECL[- ]0?(?:2454|4686|5247)|LMC[- ]ECL[- ](?:07352|06746)|SMC[- ]ECL[- ]09446|23\.4150\.200)'
for line in Path('urls.tsv').read_text().splitlines():
    key,url=line.split('\t')
    p=D/key
    if not p.exists():
        data=requests.get(url,timeout=60)
        data.raise_for_status()
        p.write_bytes(data.content)
        time.sleep(3)
    if 'arxiv.org/pdf' in url:
        q=p.with_suffix('.txt')
        if not q.exists():subprocess.run(['pdftotext','-layout',p,q],check=True)
        titles=[q.read_text()]
        print(key,'identifier hits',re.findall(terms,titles[0],flags=re.I))
    elif 'crossref' in url:
        msg=json.loads(p.read_text())['message']
        if 'items' in msg:
            titles=[' '.join(x.get('title',[])) for x in msg['items']]
        else:
            titles=msg['title']
            print(key,msg['DOI'],[msg.get(a) for a in ('update-to','updated-by','relation')])
    else:
        titles=[j.find('{*}title').text for j in ET.parse(p).findall('{*}entry')]
    for t in titles:
        if len(t)<550 and re.search('apsid',t,re.I) and re.search('Magellan|SMC|LMC|erratum',t,re.I):print(key,t[:125])
    rows.append((key,len(titles),sum(bool(re.search(terms,t,re.I)) for t in titles),hashlib.sha256(p.read_bytes()).hexdigest()))
with open('checks.csv','w')as f:
    print('key,records,identifier_matches,sha256',file=f)
    for row in rows:print(*row,sep=',',file=f)
