"""Publish one review record per TESS field star and per paired Kepler detection."""
from pathlib import Path
import json,argparse
import pandas as pd
import numpy as np
from kepleris.crossmatching.ephemerides import lookup
from kepleris.validation.nulls import paired

def decision(r,known,ls,eb):
    direct=[k for k in known if abs(k['period']/r.period-1)<.01]
    if direct:
        k=direct[0]
        return f"{k['name']} period match ({k['status']})"
    if eb:
        return 'Kirk binary host, association unresolved'
    if r.noise==0:
        return 'Degenerate scatter after filtering'
    if pd.notna(r['flags']) and r['flags']:
        return 'Withheld by diagnostics'
    ratio=r.period/ls
    if abs(ratio-round(ratio))<.01:
        return 'Dominant variability or harmonic'
    return 'Unresolved, follow-up required'

def main():
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    root=p.parse_args().root
    s=pd.read_csv(root/'survey.csv')
    long=pd.read_csv(root/'long.csv')
    long['stage']='whitened'
    blind=s[s.stage=='blind']
    residual=s[s.stage=='residual']
    products=blind[['file','sha256','id','segment','n','removed','noise','crowd']].copy()
    products.to_csv('results/products.csv',index=False,float_format='%.8g')
    tess=pd.read_csv('results/tess_checks.csv').set_index('id')
    cat=pd.read_csv('research/catalog_rank.csv').merge(pd.read_csv('research/catalog_lc.csv'),on='kepid')
    cat['id']='KIC '+cat.kepid.astype(str)
    cat=cat.set_index('id')
    long=long.merge(products[['file','noise']],on='file')
    combined=pd.concat([s,long],ignore_index=True)
    # Preserve the original gates and separately mark unusable white-noise statistics.
    bad=combined.noise.eq(0)
    combined.loc[bad,['snr','odd_even']]=np.nan
    compact='id segment stage period epoch duration depth snr events odd_even secondary sap alt centroid background flags'.split()
    combined[compact].to_csv('results/searches.csv',index=False,float_format='%.8g')
    counts={}
    keep=set()
    for key,df in combined.groupby('stage'):
        pair=paired(df)
        counts[key]=dict(curves=len(df),passing=int(df['flags'].isna().sum()),pairs=len(pair))
        keep.update([(key,k) for k in pair.id])
    rows=[]
    for _,r in combined.iterrows():
        tic=r.id.startswith('TIC')
        if tic and r.stage!='blind' or not tic and (r.stage,r.id) not in keep:
            continue
        ls=tess.at[r.id,'ls_period'] if tic else cat.at[r.id,'period_a' if r.segment<10 else 'period_b']
        recs=lookup(r.id,root)
        eb=False if tic else bool(cat.at[r.id,'eb_match'])
        info={key:r[key] for key in compact+'ra dec local event_depth positive contrast masked sinusoids'.split()}
        info.update(time_system='BTJD' if tic else 'BKJD',catalogue=' | '.join(str(k['name'])+' '+str(k['status']) for k in recs),
                    ls_period=ls,ratio=r.period/ls,kirk=None if tic else eb,
                    ntce=None if tic else int(cat.at[r.id,'ntce']),decision=decision(r,recs,ls,eb))
        rows.append(info)
    extra=pd.read_csv('results/harmonics.csv')
    for row in rows:
        if row['stage']=='residual' and row['decision'].startswith('Unresolved'):
            modes=extra[(extra.id==row['id'])&(extra.segment==row['segment'])&extra.near_integer&(extra.power>.05)]
            if len(modes):
                row['decision']='Additional oscillation harmonic'
    counts['zero_noise_rows']=int(bad.sum())
    df=pd.DataFrame(rows).sort_values(['id','stage','segment']).round(7)
    df.to_csv('candidates/catalogue.csv',index=False)
    df.to_json('candidates/catalogue.json',orient='records',double_precision=8)
    print(df.groupby(['stage','decision']).size())
    trials=pd.read_csv('results/injections.csv')
    scores=trials.groupby('tic')[['global_ok','median_ok','ensemble_ok']].mean()
    rng=np.random.default_rng(171)
    draws=scores.values[rng.integers(len(scores),size=(10000,len(scores)))].mean(1)
    counts['recovery']={column:int(trials[column].sum()) for column in scores}
    counts['bootstrap_median_minus_global']=np.quantile(draws[:,1]-draws[:,0],[.025,.975]).tolist()
    counts['bootstrap_median_minus_ensemble']=np.quantile(draws[:,1]-draws[:,2],[.025,.975]).tolist()
    counts['pass_pairs_distinct']=len({k for _,k in keep})
    counts['tess_field']=len(tess)
    counts['tess_control_and_focus']=int(pd.read_csv('research/focus/inputs.csv').filename.str.endswith('lc.fits').sum())
    counts['gaia_1to1']=len(pd.read_csv('candidates/gaia.csv'))
    counts['rejected_by_gate']=int(combined['flags'].notna().sum())
    counts['records']=len(df)
    counts['field_cadences']=int(products[products.id.str.startswith('TIC')].n.sum())
    print(counts)
    Path('results/summary.json').write_text(json.dumps(counts,indent=2)+'\n')
if __name__=='__main__':
    main()
