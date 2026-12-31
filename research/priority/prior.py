"""Reconstruct prior apsidal solutions from published tables. Work in OGLE-III keys."""
from pathlib import Path
import os,re,subprocess,hashlib
import numpy as np,pandas as pd
import requests
D=Path(os.getenv('P','papers'));D.mkdir(exist_ok=True)
R=Path('../accelerations')
sources=dict(z20='2008.08362',z14='1412.0905',z15='1512.04233',z19='1902.04961',z16='1604.02200',z13='1310.2425',h15='10.1088/0004-6256/150/1/1',h14='10.1088/0004-6256/147/6/151',h19='10.3847/1538-3881/ab44ad')
def fetch():
    digest=[]
    for code,key in sources.items():
        url='https://arxiv.org/pdf/'+key if code.startswith('z') else 'https://iopscience.iop.org/article/'+key+'/pdf'
        p=D/(code+'.pdf')
        if not p.exists():
            q=requests.get(url,timeout=90);q.raise_for_status()
            if not q.content.startswith(b'%PDF'):raise ValueError(url)
            p.write_bytes(q.content)
        if not p.with_suffix('.txt').exists():subprocess.run(['pdftotext','-layout',p,p.with_suffix('.txt')],check=True)
        digest.append((code,url,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest()))
    pd.DataFrame(digest,columns=['study','url','bytes','sha256']).to_csv('sources.csv',index=False)
def txt(k):return (D/(k+'.txt')).read_text().replace('−','-').replace('∗','').replace('‘','').splitlines()
def oldmatch():
    from common import catalog
    return catalog().reset_index().dropna(subset='old')
def vals(s):
    return re.findall(r'(-?\d+(?:\.\d+)?)\s*\(([0-9.]+)\)',s)
def extract():
    addresses=[]
    def add(code,old,t,p,e,w,u,err):
        addresses.append(dict(study=code,old=old,epoch=float(t),P_pub=float(p),e_pub=float(e),omega=float(w),U_pub=float(u),Uerr=float(err)))
    for code in ['z20','z19']:
        for line in txt(code):
            a=re.match(r'\s*OGLE[- ]([LS]MC-ECL-\d+) ',line)
            if not a:continue
            b=vals(line)
            if len(b)<8:continue
            (t,_),(p,_),(e,_),(w,_),(u,v)=b[-5:]
            add(code,'OGLE-'+a[1],float(t)-(50000 if float(t)>40000 else 0),p,e,w,u,v)
    for code,cloud in [('z14','SMC'),('z15','LMC')]:
        for line in txt(code):
            a=re.match(r'\s*#(\d+)\s+5\d{4}\.',line)
            if not a:continue
            (t,_),(p,_),(e,_),_,(w,_),(u,v)=vals(line)
            add(code,'OGLE-'+cloud+'-ECL-'+a[1],float(t)-50000,p,e,w,u,v)
    for code in ['h15','z16']:
        eb={}
        for line in txt(code):
            a=re.match(r'\s*(SMC-ECL-\d+)\s+',line)
            if not a:continue
            b=vals(line)
            if len(b)<6:continue
            if len(b)>8:
                eb[a[1]]=b[1][0]
            elif float(b[0][0])>4000:
                (t,_),(p,_),_,(w,_)=b[:4];u,v=b[-1]
                add(code,'OGLE-'+a[1],t,p,eb.get(a[1],np.nan),w,u,v)
    for d in [('05797',2964.6854,2.260994,.069,31,67,2),('05861',2963.6899,2.789121,.076,123,124,6),('06510',2960.6055,1.863564,.096,188,39,1)]:add('h19','OGLE-LMC-ECL-'+d[0],*d[1:])
    for d in [('12908',3537.5831,1.441969,.023,187,19.9,2.2),('13981',3565.0781,2.688220,.107,46,77.6,2.9),('11674',3540.2255,3.628281,.037,137,84.4,9.3)]:add('h14','OGLE-LMC-ECL-'+d[0],*d[1:])
    return pd.DataFrame(addresses)
def matches():
    from common import coord,catalog,C
    d=extract()
    # Author-designated MACHO or HV labels in the 2013 source. Alias assignment checked below.
    references=[
      ('17411','HV 982','05:29:53.00','-69:09:22.99',-659.4854,5.335221,.149,221.2,211,12),
      ('05764','HV 2274','05:02:40.80','-68:24:21.02',-1900.1460,5.7259971,.1252,71.9,126.9,7.9),
      ('12167','MACHO 78.6097.13','05:18:04.70','-69:48:19.02',2424.6888,3.1070278,.0459,27.9,48.4,12.5),
      ('19879','MACHO 81.8881.47','05:35:17.57','-69:43:18.90',2282.2431,3.8818717,.217,95.9,102.8,20),
      ('10288','MACHO 79.5377.76','05:13:23.91','-69:22:48.90',2262.6776,2.6365767,.0574,31.57,41.6,18.8)]
    pos={}
    for cloud in ('lmc','smc'):
        for line in (C/(cloud+'_3_ident.dat')).read_text().splitlines():
            fields=line.split()
            pos[fields[0]]=(coord(fields[4])*15,coord(fields[5]))
    for j,label,ra,dec,*v in references:
        key='OGLE-LMC-ECL-'+j
        pos[key]=coord(ra)*15,coord(dec)
        d.loc[len(d)]=['z13',key,*v]
    assert d.groupby('study').size().to_dict()==dict(z20=162,z19=21,z13=5,z14=18,z15=13,h14=3,h19=3,h15=27,z16=90)
    a=catalog().reset_index()
    byid=a.set_index('name')
    ids=dict(zip(a.old,a.name))
    for idx,r in d.iterrows():
        nick,number=r.old.rsplit('-',1)
        name=ids.get(r.old,f'{nick}-{int(number):05d}')
        if name not in byid.index:print('unmatched',r.old);continue
        s=byid.loc[name]
        ra,dec=pos[r.old]
        dist=np.hypot((ra-s.ra)*np.cos(np.deg2rad(dec)),dec-s.dec)*3600
        if dist>4 or abs(r.P_pub/s.P-1)>.003:
            print('mismatch',r.old,name,dist,s.P,r.P_pub)
            continue
        d.loc[idx,['name','offset_arcsec','period','note']]=name,dist,s.P,s.note
    d['ID_paper']=d.old
    for j,label,*_ in references:d.loc[(d.study=='z13')&d.old.str.endswith(j),'ID_paper']=label
    for group,files in [('atlas',['atlas/changing1','atlas/changing2']),('priority',['priorities']),('other_period',['secondaries']),('clock',['population'])]:
        names=pd.concat([pd.read_csv(R/(f+'.csv')) for f in files]).name
        d[group]=d.name.isin(names)
        print(group,len(set(names)),d.loc[d[group],'name'].nunique())
    rot=pd.read_csv(R/'rotations.csv')
    d=d.merge(rot[['name','U','lo','hi','altU']],on='name',how='left')
    d['ratio']=d.U/d.U_pub
    print('identified',d.name.notna().sum(),d.name.nunique(),'of',len(d))
    v=d.dropna(subset='U')
    print('rotations',v.name.nunique(),'of',len(rot),'matched rows',len(v))
    print(v[['name','study','U_pub','Uerr','U','ratio']].sort_values('ratio').to_string(index=False))
    print(d.loc[d.name.str.contains('07352|06746|09446|14013|19727',na=False),['name','study','U_pub','Uerr']])
    print(d.loc[d.priority|d.other_period|d.clock,'name'].to_list())
    d.to_csv('matches.csv',index=False,float_format='%.10g')
    return d
if __name__=='__main__':
    fetch()
    matches()
