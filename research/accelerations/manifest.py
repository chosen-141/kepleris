"""Immutable input list and replay. Cache TESSCut unzipped FITS members only."""
from historical import *
from subprocess import run
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def freeze():
    links=dict(paths());links.update(dict(hist()));links.update(dict(extra_files()))
    for s in (D/'used.tsv').read_text().splitlines():
        k,url=s.split('\t')[:2]
        if k.endswith(('.fits','-n0','-sectors')):links[k]=url
    needed=['smc2e','lmc2e.gz','sc5phot.tar','smc2r','lmc2r','Zasche.pdf']
    needed+= [k for k in links if k.endswith(('.fits','-n0')) or k.endswith('-sectors') and k.split('-')[0] in focus[:3]]
    needed+=[k for k,_ in paths()if not k.startswith('more')]
    data=[(k,links[k],(D/k).stat().st_size,digest(D/k)) for k in sorted(set(needed))]
    pd.DataFrame(data,columns=['file','url','bytes','sha256']).to_csv('sources.csv',index=False)
def replay():
    files=pd.read_csv('sources.csv')
    bad=[]
    for r in files.itertuples():
        f=D/r.file
        if not f.exists() and '--check' not in sys.argv:fetch((r.file,r.url))
        if not f.exists() or digest(f)!=r.sha256:bad.append(r.file)
    if bad:raise ValueError('Missing or different files. Review any collection or generated FITS header changes before continuing. '+str(bad))
    print('Checked',len(files),'files')
    if not (D/'Zasche.txt').exists():run(['pdftotext','-layout',D/'Zasche.pdf',D/'Zasche.txt'],check=True)
if __name__=='__main__':
    if '--freeze' in sys.argv:freeze()
    replay()
