"""Select higher capped score without reference to the catalogue period."""
import pandas as pd
from pathlib import Path
root=Path(__file__).parent
for suffix in ('','2'):
    rows=[pd.read_csv(root/(key+suffix+'.csv')).assign(method=key) for key in ['capped','short']]
    best=pd.concat(rows).sort_values('score',ascending=False).drop_duplicates('kic')
    best.to_csv(root/('combined'+suffix+'.csv'),index=False)
    print(suffix,len(best),best.period_match.sum(),best.also_epoch.sum())
