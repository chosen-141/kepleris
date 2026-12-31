from fetch import X,pd
import xml.etree.ElementTree as ET,json
keys=set()
for j in range(10):
 if (X/f'amc{j}').exists():print(j,[r['title'][:50] for r in json.loads((X/f'amc{j}').read_bytes())['results']][:4])
for j in range(16):
 if not (X/f'mc{j}').exists():continue
 for a in ET.parse(X/f'mc{j}').findall('{*}entry'):
    t=a.findtext('{*}title').replace('\n',' ')
    if any(k in t.lower() for k in ['triple','multiple','third','period varia','period change','eclipsing binar','timing vari','light-time','quadruple','higher-order','subsystem']):
        i=a.findtext('{*}id').split('/abs/')[1]
        keys.add((i,t))
for i,t in sorted(keys):print(i,t[:90])
