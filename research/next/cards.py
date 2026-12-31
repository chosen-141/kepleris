"""Readable records and model curves for the report and browser."""
from charts import *
import json
priority=['BLG-ECL-116892','SMC-ECL-04686','LMC-ECL-07352','LMC-ECL-14013','GD-ECL-004850','GD-ECL-005577','GD-ECL-003539','GD-ECL-002245','GD-ECL-000928','GD-ECL-004520','GD-ECL-397163','GD-ECL-422391','SMC-ECL-02454','SMC-ECL-05247']
captions=[
'The secondary eclipse moved from after the orbital midpoint to before it. TESS sampled the crossing in sector 39 and the later shift in sectors 91 and 92.',
'Hong et al. reported 29.8 years. The shorter cycle predicts the second eclipse too early in the later data. Fitting the cycle to early OGLE data gives 47.8 years.',
'The spacing increased and decreased over more than one apparent cycle. The late TESS gap is below half an orbit, as forecast.',
'Zasche et al. reported apsidal motion in 2020. Later eclipses arrive closer together than their central estimate suggests. The fitted period depends on the light-curve model.',
'TESS observed a decline after the increase seen in OGLE. The curve uses all five intervals. A quadratic trend is competitive.',
'TESS records a second crossing of the orbital midpoint. A 32-year cycle is one interpretation. Shorter cycles can also fit when timing uncertainties are increased.',
'The measured interval continued to shorten in TESS. The long-term rotation period is poorly constrained.',
'The gap crossed half an orbit and continued to grow. Additional timings would test whether the growth is slowing.',
'The separation has increased by about 7.5 percentage points. The data do not yet establish a turnover.',
'The latest measurements favor decreasing separation. The earlier fit chose a short cycle that failed to predict the late TESS gap.',
'TESS also sees an increasing gap. The latest interval is close to half an orbit.',
'The gap decreased in OGLE and continued to decrease in TESS. A linear change fits almost as well over the observed interval.',
'The early rotating model predicted later OGLE data better than the published 95-year constraint. The TESS timing is ambiguous and omitted here.',
'The revised model predicts later OGLE data better. The TESS secondary image is displaced, so only OGLE timings are shown.']
def output():
    c=rd('catalog').set_index('name')
    contents=[];cards=[];tr=rd('forecast')
    for label,description in zip(priority,captions):
        n='OGLE-'+label;r=c.loc[n];z=d[d.name==n]
        t=np.linspace(z.t.min()-80,z.t.max()+220,128)
        fits=curves(n,t)
        model='All gaps' if label.startswith('GD') else 'Early OGLE'
        series=[[round(v,2),[round(x*100,4)for x in y]]for v,y in fits]
        pts=[[row.survey,round(row.t,2),round(row.gap*100,4),round(row.error*100,4)]for row in z.itertuples()]
        contents.append(dict(name=n,p=r.period,description=description,fromDay=round(t[0],3),toDay=round(t[-1],3),curve=series,source=model,points=pts))
    Path('web.json').write_text(json.dumps(contents,ensure_ascii=False,separators=(',',':'))+'\n')
    cards=['# KEPLERIS field guide','The following 46 fields were targeted after initial screening. Positions are in degrees. Time labels use days since JD 2450000 on the approximate OGLE heliocentric scale. Sector lists include usable images only. A candidate period is conditional on its model. For all files see the [replay instructions](README.md).','[Interactive figures](https://chosen-141.github.io/kepleris/#crosscheck) · [Measurements](track.csv) · [Conjunction predictions](forecast.csv) · [Searchable catalogue](catalog.csv)']
    for n,r in c.iterrows():
        h=d[d.name==n];pr=tr[tr.name==n]
        cards.extend(['## '+n,f'**{r.status}** · {r.known}. RA {r.ra:.6f}°, Dec {r.dec:+.6f}°. Catalogue period {r.period:.7f} days.',f'OGLE and TESS sectors {r.sector}. The [analysis]({r["table"]}) gives {r.estimate:.7g} for {r.metric}.'])
        if n[5:] in priority:cards.append(captions[priority.index(n[5:])])
        if len(h):
            term=' · '.join(f'{j.survey} {j.t:.0f} / {100*j.gap:.2f}%'for j in h.itertuples())
            cards.append('Measured gaps by observing day, as a percentage of the orbit\n\n'+term+'.')
        if len(pr):
            v=pr.iloc[1];cards.append(f'A trial primary minimum at HJD {v.primary+2450000:.4f} is followed by a secondary at {v.secondary+2450000:.4f}. Check the time standard and model sensitivity before scheduling.')
        if r['sample']=='Second frequency':
            a=rd('diskchecks').set_index('name').loc[n];p=rd('diskmap')
            b=p[(p.name==n)&(p.which=='other')].iloc[0]
            cards.append(f'The best of seven daily aliases scored above three in {a.over3} of {a.sectors} sectors. The fitted residual image centre is {b.east:+.1f}″ east, {b.north:+.1f}″ north of the requested position. Low signal invalidates precise localization. See [image fits](diskmap.csv) and [OGLE rankings](second.csv).')
        cards.append(r.caution+' '+r.followup)
    Path('FIELDS.md').write_text('\n\n'.join(cards)+'\n')
if __name__=='__main__':output()
