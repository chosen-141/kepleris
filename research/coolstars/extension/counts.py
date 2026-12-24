"""Audit overlaps with the previous ledger by SHA256 and target identifier."""
import argparse
from pathlib import Path
import csv
import json

HERE=Path(__file__).resolve().parent
REPO=HERE.parents[2]


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def count(out):
    prior={r['sha256']:r['id'].replace(' ','') for r in rows(REPO/'results/products.csv')}
    for name in ['focus/inputs.csv','pulse/products.csv','rotation/controls_manifest.csv','independent/inputs.csv']:
        for r in rows(REPO/'research'/name):
            if r['filename'].endswith('_lc.fits'):
                prior[r['sha256']]='TIC'+str(int(r['filename'].split('-')[2]))
    for name in ['quarters','controls']:
        for r in rows(REPO/f'research/oscillations/{name}.csv'):
            prior[r['sha256']]='KIC'+r['kepid']
    for name in ['sources','systems']:
        for r in rows(REPO/f'research/full/{name}.csv'):
            if r['file'].endswith('llc.fits') and int(r['bytes'])>0:
                prior[r['sha256']]='KIC'+str(int(r['file'][4:13]))
    assert len(prior)==1744
    cohort={r[k] for r in rows(HERE.parent/'cohort.csv') for k in ('search','check')}
    early={r['sha256'] for r in rows(HERE.parent/'receipts.csv')}
    hashes=rows(HERE/'receipts.csv')
    assert len(hashes)==len(set(r['sha256'] for r in hashes))
    curves={r['sha256']:'TIC'+str(int(r['filename'].split('-')[2])) for r in hashes
            if r['filename'].endswith('_lc.fits')}
    main={r['sha256'] for r in hashes if r['filename'] in cohort}
    assert len(main)==len(cohort)==556
    extra=set(curves)-main
    pixels=[r for r in hashes if r['filename'].endswith('_tp.fits')]
    joined=rows(out/'joined.csv')
    target=set(curves.values())
    result=dict(prior_light_curves=len(prior),prior_ids=len(set(prior.values())),
                paired_curves=len(main),paired_samples=sum(int(r[k]) for r in joined for k in ('n_search','n_check')),
                paired_overlap_63_star_study=len(early&main),extra_curves=len(extra),
                extra_samples=sum(int(r['n']) for r in rows(out/'clocks.csv') if r['product']=='PDC'
                                  and not (r['tic']=='206327797' and r['sector'] in ['104','105'])),
                extra_overlap_63_star_study=len(early&extra),extra_overlap_prior=len(extra&prior.keys()),
                paired_overlap_prior=len(main&prior.keys()),ids=len(target),prior_id_overlap=sorted(target&set(prior.values())),
                combined_curves=len(prior.keys()|curves.keys()),combined_ids=len(target|set(prior.values())),
                additional_pixel_files=len(pixels),additional_pixel_overlap_63_star_study=len({r['sha256'] for r in pixels}&early))
    print(result)
    (out/'counts.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,default=HERE)
    count(parser.parse_args().output)
