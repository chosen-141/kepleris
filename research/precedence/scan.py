"""Additional literal alias, period and coordinate screen. No discovery significance."""
from pathlib import Path
import os,tarfile,csv,re,hashlib
X=Path(os.environ['X']);P=Path(os.environ['P']);V=Path(os.environ['V'])
rules={
'SMC-03437':{'id':r'(?<!\d)(?:SMC[- ]ECL[- ]?0?3437|SMC108\.6\.35219|SMC719\.26\.616|4689067276019771392)(?!\d)','period':r'(?<![\d.])0?\.69903\d*','RA':r'00[: ]56[: ](?:29|30|31)\.\d+','Dec':r'72[: ]02[: ]5[3456789]\.\d+','decimal':r'14\.125[0-6]\d*\s*[, &;]+\s*[-−]?72\.04[89]\d+'},
'LMC-20642':{'id':r'(?<!\d)(?:LMC[- ]ECL[- ]?20642|LMC176\.5\.42365|LMC516\.27\.75|81\.9126\.80|4657654817218732672)(?!\d)','period':r'(?<![\d.])1\.34419\d*','RA':r'05[: ]36[: ](?:55|56|57)\.\d+','Dec':r'69[: ]33[: ](?:0[56789]|10)\.\d+','decimal':r'84\.23[34]\d*\s*[, &;]+\s*[-−]?69\.55[12]\d+'}}
def corpus():
    for r in csv.DictReader(open('../clocktest/cloud_preprints.csv')):
        f=X/r['key']
        if not f.exists():continue
        with tarfile.open(f)as t:
            texts=[t.extractfile(k).read().decode('latin1') for k in t.getnames()if k.endswith(('.tex','.dat','.txt','.csv'))]
        yield r['url'],texts
    for key,path in [('priority',P),('next',V)]:
        for r in csv.DictReader(open('../'+key+('/sources.csv'if key=='priority'else'/articlehits.csv'))):
            p=path/((r.get('study') or r.get('key')).removesuffix('.pdf')+'.txt')
            if p.exists():yield r['url'],[p.read_text(errors='replace')]
if __name__=='__main__':
    with open('papers.csv','w',newline='')as out:
        w=csv.writer(out,lineterminator='\n');w.writerow(['url','target','files','chars','text_sha256','id','period','RA','Dec','decimal','joint_radec'])
        for url,texts in corpus():
            s='\n'.join(texts);d=hashlib.sha256(s.encode()).hexdigest()
            for tag,r in rules.items():
                counts=[len(re.findall(q,s,re.I)) for q in r.values()]
                both=sum(bool(re.search(r['RA'],line)and re.search(r['Dec'],line))for line in s.splitlines())
                w.writerow([url,tag,len(texts),len(s),d,*counts,both])
                if sum(counts):print(url,tag,counts,both)
