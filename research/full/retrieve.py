"""Restore the exact follow-up selection, preserving the archived ledgers."""
from acquire import fetch,root
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
out=Path(__file__).parent
def check(row):
    name,url,sha,_=fetch((row.file,row.url))
    return name,sha,sha==row.sha256
table=pd.concat([pd.read_csv(out/file) for file in ['sources.csv','systems.csv']])
with ThreadPoolExecutor(4) as pool:
    ret=pd.DataFrame(pool.map(check,table.itertuples()),columns=['file','digest','matches'])
ret.to_csv(root/'integrity.csv',index=False)
print(ret.matches.value_counts())
if not ret.matches.all():raise SystemExit('Inspect the mismatches in integrity.csv before continuing. Catalogue exports can change.')
