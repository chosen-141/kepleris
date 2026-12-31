"""Typeset the short review copy after running the figure stages. Text refers to the frozen campaign."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from pathlib import Path
import os
W=Path(os.environ['X'])
for n,f in [('text','Sans'),('bold','Sans-Bold'),('title','Serif')]:
    pdfmetrics.registerFont(TTFont(n,'/usr/share/fonts/truetype/dejavu/DejaVu'+f+'.ttf'))
pdfmetrics.registerFontFamily('text',normal='text',bold='bold')
c=Canvas(os.environ.get('REPORT',str(W/'KEPLERIS-PredictionTests.pdf')),pagesize=(612,792))
c.setTitle('KEPLERIS | When binary clocks change direction')
c.setAuthor('KEPLERIS research project · AI-assisted analysis')
ink='#122f47';green='#00756e';muted='#465e73';orange='#af4b22'
repo='https://github.com/chosen-141/kepleris'
base=repo+'/blob/main/research/'
atlas='https://chosen-141.github.io/kepleris/#orbitTest'
def text(x,y,s,pt=10,font='text',color=ink):
    c.setFillColor(HexColor(color));c.setFont(font,pt);c.drawString(x,y,s)
def line(y):
    c.setStrokeColor(HexColor('#bed2d8'));c.line(42,y,570,y)
def para(s,pt=10.8,color=ink,space=11):
    global y
    p=Paragraph(s,ParagraphStyle('p',fontName='text',fontSize=pt,leading=pt*1.44,textColor=HexColor(color)))
    h=p.wrap(528,750)[1]
    p.drawOn(c,42,y-h)
    y-=h+space
def h(s):
    global y
    y-=15;text(42,y,s,13,'bold',green);y-=9
def page(n,tag,title,lead):
    global y
    text(42,749,'K E P L E R I S',11,'bold',green)
    text(360,749,'ARCHIVAL RESEARCH    /    '+tag,8,'bold',muted)
    line(735);text(42,695,title,24,'title')
    assert pdfmetrics.stringWidth(title,'title',24)<530
    y=675;para(lead,12.1)
    line(55)
    text(42,34,'Review copy    /    No discovery priority claimed',8.5,'text',muted)
    text(392,34,'Open the atlas ↗',8.5,'bold',green);c.linkURL(atlas,(389,29,493,46))
    text(540,34,str(n)+' / 11',9,'bold')
def fig(key,caption):
    global y
    c.drawImage(str(W/(key+'.png')),39,y-191,width=534,height=191,preserveAspectRatio=True)
    y-=199;para(caption,9.2,muted,13)
def end(links):
    print('footer clearance',y-85)
    assert y>85
    x=42
    for label,link in links:
        w=pdfmetrics.stringWidth(label,'bold',9.3)
        text(x,72,label,9.3,'bold',green);c.linkURL(link,(x,68,x+w,84));x+=w+21
    assert x<595
    c.showPage()
def links(*args):
    end([(a,(base+'clocktest/'+b if b!='report' else repo+'/blob/main/PREDICTIONS.md')) for a,b in args])
page(1,'RESEARCH NOTE','A timing cycle across three decades','OGLE-LMC-ECL-20642 is a known eclipsing binary with a 1.344-day orbit. A much slower 5.75-year timing pattern predicts the brightness of this system in three other surveys. The cause remains open.')
fig('decades','The line uses OGLE I-band data alone. Each orange point averages the available MACHO colours over a season. Positive values mean later eclipses relative to the catalogue period. Both plots use minutes.')
h('Why LMC-20642 stands out')
para('The fitted timing scale is 32.8 minutes. The two eclipse halves track the same curve. Their correlations with the full timing fit are both about 0.98. The model predicts the independent MACHO red and blue, Gaia G and newer TESS measurements better than simpler clocks on average.')
h('A test with a very different instrument')
para('If the delay comes from orbital motion, spectroscopy should show the velocity of the inner binary rising by about <b>40 km/s between January 2027 and January 2030</b>. A much smaller change would challenge this explanation.')
h('Strength of the claim')
para('This campaign measured 34,936 OGLE identifiers. The study provides a cross-survey timing measurement and a prediction for expert review. It establishes neither the discovery of a new system nor the nature of a possible companion. The observations are real. AI performed the analysis and writing.',10.3)
links(('Individual records','fields.csv'),('Methods','README.md'),('Full report','report'))
page(2,'LATER TEST','What happened on unseen sectors?','After the first TESS check, we saved both OGLE timing models and the scoring rule. We then obtained the remaining sectors for LMC-20642 and LMC-05057. The predictions won in 52 of 59 usable additional sectors.')
fig('transfer','Each bar compares the correlation for the cycle model with the better of two simpler clocks in one sector. Values above zero favour the cycle. A gain of one unit here is a correlation difference of 0.01.')
h('Results for the two fields')
para('The cycle beat both the constant-period clock and the quadratic in <b>23 of 26</b> sectors for LMC-20642 and <b>29 of 33</b> for LMC-05057. The median gains over the constant-period comparison were 0.0143 and 0.0038. The fixed phase was essential to this test.')
h('The comparison has limits')
para('These are 304,509 TESS measurements. Adjacent sectors share instrumental effects and sample nearly the same part of a slow orbit. In five of six year groups per star the median gain was positive. Counting the sectors as independent trials would exaggerate confidence.')
h('What went wrong')
para('The simpler alternatives did better in sectors 35, 36 and 38 for LMC-20642, and 10, 11, 12 and 69 for LMC-05057. Five additional products failed extraction. Selection on earlier data still matters even with a successful later test.',10.3)
links(('Frozen rule','HOLDOUT.md'),('Additional sectors','second_tess.csv'),('Year groups','years.csv'))
page(3,'SPECTROSCOPY','A velocity test for January','Orbital motion changes both the light path and the velocity of an eclipsing binary. The time derivative of its light travel delay, multiplied by the speed of light, gives a velocity prediction.')
fig('speeds','Annual model values relative to an unknown systemic velocity. The shaded area spans different model choices. It is not a statistical confidence interval. The plotted lines connect January values only.')
h('An unusually consistent target')
para('For LMC-20642, twelve variants give a rise of <b>38.9 to 40.7 km/s</b> over the three years. They vary eccentricity, long-term drift, survey timing offsets and inclusion of MACHO. These variants share data. LMC-05057 is less secure because some fits reach the eccentricity limit.')
h('How to measure it')
para('Obtain several spectra near opposite quadratures, when the two sets of stellar lines should be well separated. Fit the inner orbit and infer a common velocity at each epoch. Do not compare two arbitrary single spectra. Use consistent wavelength calibration and barycentric corrections.')
h('When to look')
para('Examples for LMC-20642 from northern Chile include 8 January 2027 at 02:15 UTC and 14 January at 03:30 UTC. Each has predicted elevation near 44 degrees. Recheck visibility, weather, light curves and ephemerides before scheduling. No time has been requested.',10.3)
links(('Velocity models','velocity.csv'),('Illustrative windows','windows.csv'),('Earlier observations','historical.csv'))
page(4,'PERIOD CHANGE','When binary clocks change direction','The measured orbital periods of three binaries in a sample of possible mergers changed in the opposite direction to published predictions. The clearest case is OGLE-BLG-ECL-218952.')
fig('period','Each pair compares two stretches of OGLE photometry between 2016 and 2025. The right panel adds two earlier fits. The reference is 0.9275623914 days. Error bars describe local measurement precision only.')
h('The observation')
para('For BLG-218952 the fitted period rose by <b>1.48 seconds</b> between the two later intervals. The historical quadratic plus light travel time model gives a fall of <b>2.04 seconds</b>. The primary and secondary halves give increases of 1.37 and 1.45 seconds when timed separately.')
h('What survives a change of method')
para('Fitting two Fourier harmonics gives +1.51 seconds instead of +1.48 with five. Omitting one observing season in each interval gives +1.33 to +1.54 seconds across 15 combinations. BLG-314826 and BLG-151250 also retain positive changes in this test.')
h('What the data can establish')
para('These are changes in apparent period. A moving binary can change its light travel time. Magnetic activity or changing eclipse shapes can move a photometric minimum. None of the three stars is established to be moving toward or away from a merger.',10.2)
links(('All period fits','periods.csv'),('Comparison','period_change.csv'),('Season omissions','leave.csv'),('Methods','README.md'))
page(5,'TWO TELESCOPES','A prediction several hours early','OGLE-BLG-ECL-314826 is the best target for an independent check. Its timing error grows across three later OGLE seasons and the brighter parts of the TESS waveform arrive at different phases than the historical model predicts.')
fig('arrivals','The shaded region begins after all published timings. Each TESS square is a noisy phase estimate on the branch nearest the updated prediction. Its uncertainty comes from deleting two-day groups.')
h('A forecast made from the ground')
para('Extrapolating the first and last later OGLE phase residuals gives delays of 3.50 and 3.56 hours at TESS sectors 91 and 92. On the nearest phase branch the measured values are 3.34 and 3.99 hours. The complete eclipse pattern matters because the two minima look alike.')
h('A check that does not choose a phase branch')
para('At fixed phase the correlation with the old prediction is −0.062 and −0.081. The updated prediction gives +0.136 and +0.092. It wins in all 22 two-day deletion checks of the central aperture. The checks overlap and share the same images.')
h('An observation that can decide between clocks')
para('The strongest sector 91 pixel lies 122 arcseconds away. Sector 92 peaks within 7 arcseconds. Obtain resolved photometry spanning both eclipses across several nights. Near July 2027 the two extrapolations differ by 5.78 hours for the same cycle.',10.1)
links(('TESS checks','forced.csv'),('Phases','satellite_phase.csv'),('Timing alternatives','forecast.csv'))
page(6,'SELECTION','How often are eclipses late?','For 28 of 32 systems selected for rapidly shrinking periods, the median eclipse arrives later than predicted. A second method gives the same count. The sample selection is central to the interpretation.')
fig('group','Left, each green point is one system, sorted within each interval. The orange bar is the median. Right, each point summarizes 250 synthetic timing recovery trials with the real sampling of one star.')
h('The result is useful for predicting eclipse times')
para('The typical absolute error across systems was 945 seconds. A model that stops the secular acceleration at day 9400 while retaining the fitted outer delay gives 502 seconds. That simple alternative wins for 26 of 32 systems. The date was a diagnostic choice.')
h('The comparison group explains why caution matters')
para('Among 90 fast changers with the smallest gaps between successive phase estimates, 25 of 32 selected for decreasing periods were late and 49 of 58 selected for increasing periods were early. Selection for extreme past rates can make forecasts overshoot in either direction.')
h('What the artificial shifts test')
para('The second-harmonic timing method recovered 30,850 of 32,000 injected offsets within 300 seconds. Under zero shift, 4,016 of 8,000 were positive. This tests sampling and noise, without simulating long-lived starspots or selection of the original sample.',10.1)
links(('Per-star results','stress.csv'),('Other fast changers','direction.csv'),('Synthetic trials','recovery.csv'))
page(7,'TABLE AUDIT','Two apparent half-cycle omissions','Two entries for BLG-314826 in the machine-readable Table 4 of Hong et al. (2024) disagree with its printed quadratic ephemeris by nearly half an orbit. This is a reproducible table discrepancy.')
fig('audit','Both panels compare the table’s observed time less its listed residual with the printed formula. The vertical units change from hours to seconds. The two orange points are unchanged observations.')
h('The smallest repair consistent with the formula')
para('The two times are HJD 2452453.8304 and 2453184.9741. Replacing cycle numbers −5690 and −4775 by −5690.5 and −4775.5 changes errors of about 34,530 seconds to 14 and 12 seconds. There is no change to the recorded time or eclipse depth.')
h('Why the distinction matters')
para('Regressing the model times on all 39 integer cycle labels gives 4,741 seconds RMS error. With the two changes, the RMS falls to 2.26 seconds. The fitted period derivative returns to the reported −6.78 millionths of a day per year.')
h('A precise question for the authors')
para('Did integer formatting in the electronic table drop two half cycles? The original photometry gives mixed preferences for the eclipse identity. This audit concerns the serialized cycle labels. It gives no evidence that the authors used the wrong cycles in their fit.',10.2)
end([('Source paper','https://doi.org/10.3847/1538-3881/ad10aa'),('Audit rows',base+'clocktest/cycle_audit.csv'),('Photometry check',base+'clocktest/label_test.csv')])
page(8,'COMPANIONS','Testing a proposed brown dwarf','The published central light travel time signal for BLG-200302 cannot by itself explain the size of the observed timing excursion. The status of the proposed companion remains unresolved.')
fig('published','List A and B are from Hajdu et al. (2019). Bars compare each published central orbit with a steady period after early calibration. The right panel uses the current catalogue period to display the two curves.')
h('An amplitude test independent of the outer period')
para('The projected scale of 15.5 solar radii is 36 seconds of light travel. A single Keplerian delay cannot span more than twice this value. In three time windows the middle mean lies 226 seconds above the line between the endpoints. The published model predicts −10 seconds.')
h('Allowing a steady period derivative')
para('A second test cancels every quadratic timing trend by construction. Its normalized contrast is 106 seconds, with a 36-second bound at the quoted scale. Separate Fourier orders 2, 4 and 6 give 109, 109 and 109 seconds after rounding. These share the same data.')
h('The larger benchmark')
para('Of 739 eligible historical solutions without a parabolic term, 729 beat the linear clock on early dates and 443 did so on later dates. Large errors on extrapolation can reflect uncertain elements, period changes or changing surface brightness.',10.1)
end([('Source paper','https://doi.org/10.1093/mnras/stz592'),('Contrast','https://github.com/chosen-141/kepleris/blob/main/research/clocktest/contrast.csv'),('Benchmark',base+'clocktest/ensemble.csv')])
page(9,'MAGELLANIC CLOUDS','Two cycles worth following','An exploratory search found timing patterns common to the two eclipses of several Magellanic Cloud binaries. The photometry alone cannot identify a third star or establish publication priority.')
fig('clouds','Each point comes from a separate half of an orbital light curve in an observing interval. The continuous line is a sinusoid plus a linear correction fitted to the full I-band timing measurements.')
h('Which patterns transfer?')
para('Of 225 ranked light curves, ten improve the brightness prediction by at least 5% on both OGLE-IV V and older OGLE-III I relative to a fitted linear clock. Selection used these outcomes. They cannot then serve as an untouched validation sample.')
h('Two follow-up targets')
para('The cycles are about 2,101 days in LMC-20642 and 2,205 days in SMC-02828. For the latter, 1,697 additional MACHO measurements support the OGLE prediction. Errors fall by 20% in red and 22% in blue versus the steady clock. Crowding remains a concern.')
h('Research status')
para('The data come from the OGLE team, Hong et al., Hajdu et al., Gaia, NASA TESS and the historical survey archives. KEPLERIS used AI for analysis and writing. The work awaits independent scientific review. No new planet or stellar merger is confirmed.',10.2)
links(('Cloud fits','cloud_models.csv'),('MACHO check','smc_check.csv'),('Full report','report'))
page(10,'RETROSPECTIVE TEST','Can the older observations predict 2025?','After target selection, we rebuilt the brightness template with OGLE III alone. We searched periods from 500 to 6,000 days using early observations, adding MACHO where available. OGLE IV supplied the later test.')
fig('forward','The points show the later timing shifts measured against the earlier template. The lines join forecasts at these dates. The vertical scales differ because a quadratic fit extrapolates poorly in the second system.')
h('The strongest forecast')
para('For LMC-20642 the cycle predicts 23 later timing bins with median absolute error <b>138 seconds</b>, versus 1,778 seconds for the steady clock and 1,272 for the quadratic. The period from older data is 2,097 days. Shorter Fourier templates give errors of 189 and 330 seconds.')
h('An important difference between targets')
para('SMC-02828 also passes this check, with 99 seconds median error versus 583 for the steady clock. For LMC-05057 the cycle reduces the typical timing error, yet the steady clock predicts the full later brightness curve slightly better by correlation.')
h('Where is the light coming from?')
para('Fitting a simple image model to TESS gives a typical offset of 1.55 arcseconds for LMC-20642. This is much smaller than one pixel, but the instrument response and close neighbours limit the accuracy. Resolved observations are still needed.',10.1)
links(('Early fits','early_coeff.csv'),('Later test','early_test.csv'),('Image fits','centers.csv'),('Neighbours','crowd.csv'))
page(11,'ADDITIONAL TARGET','A nine-month velocity test','OGLE-SMC-ECL-03437 offers a shorter experiment. Its two eclipse halves independently select periods near 597 days. A joint OGLE fit gives a 596-day cycle with a timing semiamplitude of 16 minutes.')
fig('quick','Left, the two halves of the OGLE light curve move together. Right, each symbol is a conditional model prediction for the change in systemic velocity since 15 January 2027. No spectra were used.')
h('What an observer could check')
para('For 15 January to 15 October 2027 eight model variants predict a rise of <b>65 to 68 km/s</b> if the delay is caused by orbital motion. The dates were chosen after looking across five systems. Refitting circular models to resampled residuals gives a wider range, roughly 60 to 76 km/s.')
h('Why this is a secondary target')
para('All three Gaia bands favour the cycle. However, OGLE III alone predicts later OGLE IV timing with only a modest improvement. We could not obtain the proposed MACHO comparison. Continuing photometry is important before committing to spectroscopy.')
h('Practical limits')
para('The target is Gaia DR3 4689067276019771392 at G about 16.5. Measure both stars across the 0.699-day orbit with consistent calibration. A different common velocity trend would challenge the timing interpretation. The cause and prior literature remain open.',10.2)
links(('Date pairs','short_pairs.csv'),('Velocity models','short_velocity.csv'),('Window examples','quick_windows.csv'),('Resampling','quick.csv'))
c.save()
