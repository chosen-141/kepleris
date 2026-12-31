from db import *
import xml.etree.ElementTree as ET
import subprocess,re,time
def run():
    jobs=[];refs={}
    for j,query in enumerate(['all:TESS AND ti:quadruple','ti:doubly AND ti:eclipsing','all:bulge AND ti:triple AND all:OGLE','ti:apsidal AND all:bulge','all:OGLE AND ti:quadruple','ti:eclipsing AND ti:catalog AND all:Kostov']):
        key='articles'+str(j);url='https://export.arxiv.org/api/query?'+urlencode(dict(search_query=query,max_results=80))
        out=lookup((key,url));jobs.append(out)
        if (V/key).exists():
            for entry in ET.parse(V/key).findall('{*}entry'):
                title=' '.join(entry.findtext('{*}title').split());id=entry.findtext('{*}id').split('/')[-1].split('v')[0]
                if re.search('catalog|search|survey|multiple|OGLE|bulge|candidate|collection|doubly|TESS.*quadruple|quadruple.*TESS',title,re.I):
                    refs[id]=title
        time.sleep(3)
    pd.DataFrame(refs.items(),columns=['id','title']).to_csv(V/'literature.csv',index=False)
    pd.DataFrame(jobs,columns='key url status bytes hash'.split()).to_csv('articles.csv',index=False)
def inspect(ids):
    jobs=[]
    for i in ids:
        key=i+'.pdf';url='https://arxiv.org/pdf/'+i
        info=lookup((key,url))
        p=V/key
        if not p.exists():continue
        s=subprocess.check_output(['pdftotext','-layout',p,'-'],stderr=subprocess.DEVNULL).decode(errors='replace')
        (V/(i+'.txt')).write_text(s)
        hits=[q for q in ['116892','197919','074538','139689','BLG179.8.71048','1.62738','1.14228','0.64491','0.84429','CAR116.4.20675','CAR117.1.5563','5241466285787840000']if q in s]
        jobs.append([*info,len(s),' '.join(hits)])
        print(i,hits,flush=True)
    pd.DataFrame(jobs,columns='key url status bytes hash characters hits'.split()).to_csv('articlehits.csv',index=False)
if __name__=='__main__':
    if len(sys.argv)>1:inspect(sys.argv[1:])
    else:run()
