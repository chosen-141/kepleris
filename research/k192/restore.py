"""Restore both the companion metadata and the six inputs for the clock audit."""
from fetch import *
import pandas as pd,sys
if __name__=='__main__':
    folder=Path(sys.argv[1]);folder.mkdir(parents=True,exist_ok=True)
    names={'variables','koi.csv','tce.csv','ps','toi','stellar'}
    for f in ['../newplanets/catalogs.csv','../newplanets/references.csv','sources.csv']:
        for r in pd.read_csv(f).itertuples():
            if f!='sources.csv' and r.file not in names:continue
            p=(folder if f!='sources.csv' else root)/r.file
            if not p.exists():
                x=requests.get(r.url,timeout=120);x.raise_for_status();p.write_bytes(x.content)
            if hashlib.sha256(p.read_bytes()).hexdigest()!=r.sha256:
                print('Changed input, compare to archived values',p)
                if p.suffix=='.gz':raise ValueError(p)
