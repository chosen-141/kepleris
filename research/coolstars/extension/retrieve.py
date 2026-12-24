"""Acquire all named input products and verify the saved content digests."""
import argparse
import csv
from pathlib import Path
from acquire import fetch

p=argparse.ArgumentParser()
p.add_argument('cache',type=Path)
cache=p.parse_args().cache
cache.mkdir(exist_ok=True,parents=True)
for row in csv.DictReader((Path(__file__).parent/'receipts.csv').open()):
    name,digest=fetch(cache/row['filename'])
    if digest!=row['sha256']:
        raise RuntimeError('Absent or changed product '+name)
