"""Typeset the short review copy after running plots.py. Text refers to the frozen campaign."""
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
atlas='https://chosen-141.github.io/kepleris/#prediction'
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
    text(540,34,str(n)+' / 6',9,'bold')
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
    end([(a,base+'clocktest/'+b) for a,b in args])
page(1,'PERIOD CHANGE','When binary clocks change direction','The measured orbital periods of three binaries in a sample of possible mergers changed in the opposite direction to published predictions. The clearest case is OGLE-BLG-ECL-218952.')
fig('period','Each pair compares two stretches of OGLE photometry between 2016 and 2025. The right panel adds two earlier fits. The reference is 0.9275623914 days. Error bars describe local measurement precision only.')
h('The observation')
para('For BLG-218952 the fitted period rose by <b>1.48 seconds</b> between the two later intervals. The historical quadratic plus light travel time model gives a fall of <b>2.04 seconds</b>. The primary and secondary halves give increases of 1.37 and 1.45 seconds when timed separately.')
h('What survives a change of method')
para('Fitting two Fourier harmonics gives +1.51 seconds instead of +1.48 with five. Omitting one observing season in each interval gives +1.33 to +1.54 seconds across 15 combinations. BLG-314826 and BLG-151250 also retain positive changes in this test.')
h('What the data can establish')
para('These are changes in apparent period. A moving binary can change its light travel time. Magnetic activity or changing eclipse shapes can move a photometric minimum. None of the three stars is established to be moving toward or away from a merger.',10.2)
links(('All period fits','periods.csv'),('Comparison','period_change.csv'),('Season omissions','leave.csv'),('Methods','README.md'))
page(2,'TWO TELESCOPES','A prediction several hours early','OGLE-BLG-ECL-314826 is the best target for an independent check. Its timing error grows across three later OGLE seasons and the brighter parts of the TESS waveform arrive at different phases than the historical model predicts.')
fig('arrivals','The shaded region begins after all published timings. Each TESS square is a noisy phase estimate on the branch nearest the updated prediction. Its uncertainty comes from deleting two-day groups.')
h('A forecast made from the ground')
para('Extrapolating the first and last later OGLE phase residuals gives delays of 3.50 and 3.56 hours at TESS sectors 91 and 92. On the nearest phase branch the measured values are 3.34 and 3.99 hours. The complete eclipse pattern matters because the two minima look alike.')
h('A check that does not choose a phase branch')
para('At fixed phase the correlation with the old prediction is −0.062 and −0.081. The updated prediction gives +0.136 and +0.092. It wins in all 22 two-day deletion checks of the central aperture. The checks overlap and share the same images.')
h('An observation that can decide between clocks')
para('The strongest sector 91 pixel lies 122 arcseconds away. Sector 92 peaks within 7 arcseconds. Obtain resolved photometry spanning both eclipses across several nights. Near July 2027 the two extrapolations differ by 5.78 hours for the same cycle.',10.1)
links(('TESS checks','forced.csv'),('Phases','satellite_phase.csv'),('Timing alternatives','forecast.csv'))
page(3,'SELECTION','How often are eclipses late?','For 28 of 32 systems selected for rapidly shrinking periods, the median eclipse arrives later than predicted. A second method gives the same count. The sample selection is central to the interpretation.')
fig('group','Left, each green point is one system, sorted within each interval. The orange bar is the median. Right, each point summarizes 250 synthetic timing recovery trials with the real sampling of one star.')
h('The result is useful for predicting eclipse times')
para('The typical absolute error across systems was 945 seconds. A model that stops the secular acceleration at day 9400 while retaining the fitted outer delay gives 502 seconds. That simple alternative wins for 26 of 32 systems. The date was a diagnostic choice.')
h('The comparison group explains why caution matters')
para('Among 90 fast changers with the smallest gaps between successive phase estimates, 25 of 32 selected for decreasing periods were late and 49 of 58 selected for increasing periods were early. Selection for extreme past rates can make forecasts overshoot in either direction.')
h('What the artificial shifts test')
para('The second-harmonic timing method recovered 30,850 of 32,000 injected offsets within 300 seconds. Under zero shift, 4,016 of 8,000 were positive. This tests sampling and noise, without simulating long-lived starspots or selection of the original sample.',10.1)
links(('Per-star results','stress.csv'),('Other fast changers','direction.csv'),('Synthetic trials','recovery.csv'))
page(4,'TABLE AUDIT','Two apparent half-cycle omissions','Two entries for BLG-314826 in the machine-readable Table 4 of Hong et al. (2024) disagree with its printed quadratic ephemeris by nearly half an orbit. This is a reproducible table discrepancy.')
fig('audit','Both panels compare the table’s observed time less its listed residual with the printed formula. The vertical units change from hours to seconds. The two orange points are unchanged observations.')
h('The smallest repair consistent with the formula')
para('The two times are HJD 2452453.8304 and 2453184.9741. Replacing cycle numbers −5690 and −4775 by −5690.5 and −4775.5 changes errors of about 34,530 seconds to 14 and 12 seconds. There is no change to the recorded time or eclipse depth.')
h('Why the distinction matters')
para('Regressing the model times on all 39 integer cycle labels gives 4,741 seconds RMS error. With the two changes, the RMS falls to 2.26 seconds. The fitted period derivative returns to the reported −6.78 millionths of a day per year.')
h('A precise question for the authors')
para('Did integer formatting in the electronic table drop two half cycles? The original photometry gives mixed preferences for the eclipse identity. This audit concerns the serialized cycle labels. It gives no evidence that the authors used the wrong cycles in their fit.',10.2)
end([('Source paper','https://doi.org/10.3847/1538-3881/ad10aa'),('Audit rows',base+'clocktest/cycle_audit.csv'),('Photometry check',base+'clocktest/label_test.csv')])
page(5,'COMPANIONS','Testing a proposed brown dwarf','The published central light travel time signal for BLG-200302 cannot by itself explain the size of the observed timing excursion. The status of the proposed companion remains unresolved.')
fig('published','List A and B are from Hajdu et al. (2019). Bars compare each published central orbit with a steady period after early calibration. The right panel uses the current catalogue period to display the two curves.')
h('An amplitude test independent of the outer period')
para('The projected scale of 15.5 solar radii is 36 seconds of light travel. A single Keplerian delay cannot span more than twice this value. In three time windows the middle mean lies 226 seconds above the line between the endpoints. The published model predicts −10 seconds.')
h('Allowing a steady period derivative')
para('A second test cancels every quadratic timing trend by construction. Its normalized contrast is 106 seconds, with a 36-second bound at the quoted scale. Separate Fourier orders 2, 4 and 6 give 109, 109 and 109 seconds after rounding. These share the same data.')
h('The larger benchmark')
para('Of 739 eligible historical solutions without a parabolic term, 729 beat the linear clock on early dates and 443 did so on later dates. Large errors on extrapolation can reflect uncertain elements, period changes or changing surface brightness.',10.1)
end([('Source paper','https://doi.org/10.1093/mnras/stz592'),('Contrast','https://github.com/chosen-141/kepleris/blob/main/research/clocktest/contrast.csv'),('Benchmark',base+'clocktest/ensemble.csv')])
page(6,'MAGELLANIC CLOUDS','Two cycles worth following','An exploratory search found timing patterns common to the two eclipses of several Magellanic Cloud binaries. The photometry alone cannot identify a third star or establish publication priority.')
fig('clouds','Each point comes from a separate half of an orbital light curve in an observing interval. The continuous line is a sinusoid plus a linear correction fitted to the full I-band timing measurements.')
h('Which patterns transfer?')
para('Of 225 ranked light curves, ten improve the brightness prediction by at least 5% on both OGLE-IV V and older OGLE-III I relative to a fitted linear clock. Selection used these outcomes. They cannot then serve as an untouched validation sample.')
h('Two follow-up targets')
para('The fitted timing cycles are approximately 2,101 days in LMC-20642 and 2,205 days in SMC-02828. The implied timing scales are about 33 and 13 minutes. Check velocities and image centroids, test alternative periods, and resolve survey aliases before interpreting these as orbital signals.')
h('Research status')
para('The data come from the OGLE team, Hong et al., Hajdu et al., Gaia, NASA TESS and the historical survey archives. KEPLERIS used AI for analysis and writing. The work awaits independent scientific review. No new planet or stellar merger is confirmed.',10.2)
links(('Cloud fits','cloud_models.csv'),('Cross-checks','external.csv'),('Full report','../../PREDICTIONS.md'.replace('../../','../')))
c.save()
