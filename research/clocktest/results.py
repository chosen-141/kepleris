"""Dossiers for all studied subgroups, with sky matches and branch-aware limitations."""
from fetch import *
from common import catalog
import json
def table():
    return pd.concat([pd.read_csv(k+'.csv',dtype={'id':str})for k in ['near','follow_near','mc_near']])
def summary():
    sky=table()
    fields=[]
    for f in sorted(X.glob('gaOGLE*')):
        q=pd.read_csv(f,dtype={'source_id':str})
        q['field']=f.name[2:]
        fields.append(q)
    if fields:pd.concat(fields).to_csv('astrometry.csv',index=False)
    T=pd.concat([pd.read_csv(k+'.csv')for k in ['forced','space']])
    T=T[T.band.str.startswith('s')].copy();T['sector']=T.band.str[1:].astype(int)
    Q=pd.concat([T,pd.read_csv('all_tess.csv')])
    ids=pd.read_csv('merger_fields.csv',index_col=0)
    C=pd.read_csv('cloud_models.csv').query("model=='cycle'").set_index('name')
    S=pd.read_csv('stress.csv',index_col=0)
    G=pd.read_csv('period_change.csv').query('K==5').set_index('name')
    D=pd.read_csv('targets.csv',index_col=0)
    notes={'218952':'Primary target for a period check. Both eclipse halves lengthen and the late TESS phase is uncertain.','314826':'Large positive residual. Table 4 has two apparent half-cycle omissions. TESS sector 91 has a displaced peak.','151250':'Positive two-arc change. The long outer model remains uncertain.','264774':'Large positive drift with ambiguous last half-cycle.','218355':'Negative drift. Check changes in both eclipse times.','224851':'OGLE V also trends late. Crowded TESS images limit localization.','169991':'An extreme published rate. Season deletion allows either sign.'}
    tips={'03437':'Exploratory velocity test for January and October 2027. Strong Gaia match, weak prediction from OGLE III alone. See short_pairs.csv.', '20642':'Best cross-survey timing signal. Test the predicted velocity rise near 40 km/s.','05057':'Both MACHO colours favour the cycle. Sensitivity to eccentricity is large.','02828':'Gaia G and both MACHO colours support the timing model. Crowding remains a concern.','17823':'Reject the simple cycle. The quadratic predicts historical and Gaia data better.','15444':'The cycle extrapolates poorly to MACHO.','11658':'Already studied for inclination changes. A second eclipse pattern may bias timing.'}
    out=[]
    for n in [*D.index,*G.index,*[k for k in S.index if k not in G.index],*C.index]:
        a=sky[sky.name==n].sort_values('sep')
        gaia='unresolved'
        if len(a) and a.iloc[0].sep<.7:gaia='Gaia DR3 '+a.iloc[0].id+' (%.3f arcsec)'%a.iloc[0].sep
        sectors=' '.join(map(str,sorted(set(Q[Q.name==n].sector))))
        if n in D.index:
            r=D.loc[n]
            P,desc={'200302':(.2409495,'Proposed substellar system. A single 36 s projected delay is insufficient.'),'194940':(.4654535,'Earlier 5.9 yr timing lead. Gaia G supports the eclipse waveform. Priority open.'),'280041':(.3709233,'Known 9.5 yr variation from Hong et al. 2022 Table 3.')}[n[-6:]]
            status='known binary';source='OGLE IV, Gaia, TESS'
            dates='See space.csv for sector and band mean times'
            value=desc
            file='space.csv';figure='published.svg' if n.endswith('200302') else '../extend/waves.svg'
            action='Measure both eclipse minima and obtain resolved velocities.'
        elif n in S.index:
            r=ids.loc[n]
            status='published potential merger';source='Hong et al. 2024, OGLE IV'
            P=pd.read_csv('reconstruction.csv',index_col=0).loc[n].P
            s=S.loc[n];dates='%.1f to %.1f'% (s.day1,s.day2)
            value='Median late residual %+.0f s. '%s.late
            if n in G.index:value+='Local period change %+.3f s versus %+.3f s expected. '%(G.loc[n].change,G.loc[n].expected)
            value+=notes.get(n[-6:],'No merger inference.')
            file='stress.csv';figure='arrivals.svg' if n[-6:] in ('314826','218952') else 'period.svg'
            action='Time repeated resolved minima near the alternatives in forecast.csv where available.'
        else:
            r=catalog().loc[n]
            P=r.P
            source='OGLE III and IV. Additional series in external.csv, smc_check.csv and all_tess.csv'
            dates='See cloud_shifts.csv and external.csv'
            s=C.loc[n];status='exploratory timing pattern'
            value='Fitted %.1f d cycle, %.1f minute scale. '%(s['T'],np.hypot(s['cos'],s['sin'])*P*1440)+tips.get(n[-5:],'Inspect external controls before any follow-up.')
            action='Obtain multiple spectra across the inner orbit at widely separated outer phases.'
            file='cloud_models.csv';figure='decades.svg' if n.endswith(('20642','05057')) else ('gallery.svg' if list(C.index).index(n)<5 else 'gallery2.svg')
        out.append([n,r.ra,r.dec,P,status,gaia,sectors,source,dates,value,'Check blends, varying eclipse shape, aliases and alternative timing laws. No novelty established.',action,file,figure])
    d=pd.DataFrame(out,columns='name ra_deg dec_deg period_day status counterpart TESS_sectors source day_HJD_minus_2450000 result limits followup evidence figure'.split())
    d.to_csv('fields.csv',index=False,float_format='%.12g')
    d.to_json('fields.json',orient='records',indent=2,double_precision=11)
    print(len(d),len(d.name.unique()))
if __name__=='__main__':summary()
