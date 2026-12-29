"""Restore the frozen sample only. Abort if numerical inputs have changed."""
from target import *
import subprocess
def retrieve(f):
    for x in pd.read_csv(f).itertuples():
        if f!='sources.csv' and x.file not in ['koi.csv','tce.csv','variables']:continue
        p=C/x.file
        if not p.exists():
            r=requests.get(x.url,timeout=75);r.raise_for_status()
            p.write_bytes(r.content)
        if hashlib.sha256(p.read_bytes()).hexdigest()!=x.sha256:
            print('Updated catalog or product',x.file)
            if f!='sources.csv' or x.kind in ['Kepler','Gaia','ZTF'] or x.file.startswith('gaia'):raise RuntimeError(x.file)
if __name__=='__main__':
    for n in ['../newplanets/catalogs.csv','../newplanets/references.csv','sources.csv']:retrieve(n)
    subprocess.run([sys.executable,'pairs.py',str(C)],check=True)
    pos(C)
    for n in ['compare','profiles','stress','clock','figures','verify']:
        subprocess.run([sys.executable,n+'.py'],check=True)
