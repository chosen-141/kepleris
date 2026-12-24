"""Refresh neighbours and metadata. Never overwrite archival observations."""
import argparse
import json
from pathlib import Path
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent


def main():
    p = argparse.ArgumentParser()
    p.add_argument("cache", type=Path)
    p.add_argument("--output", type=Path, default=ROOT)
    args = p.parse_args()
    stars = pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    rows = []
    for tic in [129740457,129764950,117874958,7129303,62301042]:
        s = stars.loc[tic]
        path = args.cache / f'mast{tic}'
        if not path.exists():
            q = dict(service='Mast.Catalogs.Tic.Cone', format='json',
                     params=dict(ra=float(s.ra),dec=float(s.dec),radius=.02))
            r = requests.get("https://mast.stsci.edu/api/v0/invoke",
                             params={'request':json.dumps(q)},timeout=60)
            r.raise_for_status()
            if r.json()['status'] != 'COMPLETE':
                raise ValueError('Partial TIC result')
            path.write_bytes(r.content)
        for source in json.loads(path.read_text())['data']:
            keys = 'ID ra dec Tmag pmRA pmDEC plx GAIA TWOMASS'.split()
            rows.append(dict(centre=tic,**{k:source.get(k) for k in keys}))
    pd.DataFrame(rows).to_csv(args.output/'neighbours.csv',index=False,float_format='%.10g')


if __name__ == "__main__":
    main()
