"""Join the most consequential timing checks to catalogue positions and observing spans."""
import pandas as pd,numpy as np
from glob import glob
def build():
    records=[]
    def add(n,ra,dec,P,source,span,ids,result,caution,nextstep,table,plot):
        records.append(dict(name=n,ra_deg=ra,dec_deg=dec,P_day=P,observations=source,dates=span,match=ids,result=result,limits=caution,followup=nextstep,evidence=table,figure=plot))
    a=pd.read_csv('blg3_top.csv',index_col=0)
    seasons=pd.concat([pd.read_csv(p)for p in glob('season_*.csv')])
    orbits=pd.read_csv('orbits.csv').query("test=='all' and degree==1 and eccentric").set_index('name')
    for tag in ['194940','280041','350456','306321']:
        n='OGLE-BLG-ECL-'+tag;r=a.loc[n];d=seasons[seasons.name==n].day
        if n in orbits.index:
            v=orbits.loc[n];result=f'Timing modulation. Conditional eccentric fit {v.period:.2f} yr. Projected delay scale {v.seconds:.0f} s.'
        else:
            v=pd.read_csv('changes.csv',index_col=0).loc[n];result=f'Local rates {v.r3:+.3f} to {v.r4:+.3f} s/yr'
        add(n,r.ra,r.dec,r.P,'OGLE I and V, ground',f'Season means {d.min():.1f} to {d.max():.1f} HJD−2450000','OGLE '+r.type+' '+{"194940":"BLG507.31.25471","280041":"BLG513.20.55730","350456":"BLG519.08.161362","306321":"BLG520.15.142526"}[tag],result,'Known binary. Spots, secular terms, light time or changing shape. Priority unresolved.','Time both eclipses and measure systemic radial velocities.','orbits.csv' if n in orbits.index else 'changes.csv','waves.svg' if n in orbits.index else 'reversals.svg')
    a=pd.read_csv('../next/all_fields.csv',index_col=0)
    for n,result,match,limits,follow,table,fig in [
        ('OGLE-GD-ECL-001749','0.94055 d additional waveform. Blue minus red 0.464 percentage points.','Gaia DR3 5241466285787840000','Blending, rotation, pulsation or another binary.','Resolve the two periods with spectra and high resolution images.','../sourcecheck/color.csv','colour.svg'),
        ('OGLE-LMC-ECL-07352','15.20 yr conditional apsidal cycle','Known OGLE binary','Model geometry and third light.','Test eclipse separation near HJD 2461700.','combined.csv','history.svg'),
        ('OGLE-BLG-ECL-116892','Correlation 0.996 with older geometric solution in Gaia G','Gaia DR3 4055946799703496448','Partial cycle and crowding.','Measure future primary and secondary minima.','gaia_scores.csv','gaia.svg')]:
        r=a.loc[n]
        add(n,r.ra,r.dec,r.period,'OGLE and TESS sectors '+str(r.sector)+', Gaia DR3'+(', MACHO' if '07352' in n else ''),"Gaia 6893.94 onward, JD−2450000" if "1749" in n else f'Prior series {r["first"]} to {r["last"]} JD−2450000',match,result,limits,follow,table,fig)
    times=pd.concat(pd.read_csv(p)for p in glob('../ephemerides/timings_*.csv'))
    for r in pd.read_csv('../ephemerides/targets.csv').head(2).itertuples():
        d=times[(times.kic==r.kic)&(times['mode']=='pdc')&times.ok]
        add(r.name,r.ra,r.dec,r.period,'Kepler quarters and TESS sectors '+', '.join(d.file),f'Mean dates {d.bkjd.min():.2f} to {d.bkjd.max():.2f} BKJD',f'KIC {r.kic}, TIC {r.tic}','Published central decay disfavoured on Kepler clock.' if r.kic==11446443 else 'Velocity term predicts TESS delays.','Known planet. Shared data and possible instrument offsets.','Check individual timings and instrument calibrations.','../ephemerides/comparisons.csv','timing.svg')
    q=pd.DataFrame(records);q.to_csv('fields.csv',index=False);q.to_json('fields.json',orient='records',force_ascii=False,indent=2)
if __name__=='__main__':build()
