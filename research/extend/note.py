"""Typeset the short review copy after running plots.py. Text refers to the frozen campaign."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.platypus import Paragraph
from reportlab.lib.styles import ParagraphStyle
from pathlib import Path
import os
W=Path(os.environ['W'])
for n,f in [('text','Sans'),('bold','Sans-Bold'),('title','Serif')]:
    pdfmetrics.registerFont(TTFont(n,'/usr/share/fonts/truetype/dejavu/DejaVu'+f+'.ttf'))
pdfmetrics.registerFontFamily('text',normal='text',bold='bold')
c=Canvas(os.environ.get('REPORT',str(W/'KEPLERIS-ArchiveTests.pdf')),pagesize=(612,792))
c.setTitle('KEPLERIS | Testing orbital clocks across surveys')
c.setAuthor('KEPLERIS research project · AI-assisted analysis')
ink='#122f47';green='#00756e';muted='#465e73';orange='#af4b22'
repo='https://github.com/chosen-141/kepleris'
base=repo+'/blob/main/research/'
atlas='https://chosen-141.github.io/kepleris/#archive'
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
page(1,'TIMING','A 5.9-year rhythm in eclipse times','The two eclipses of OGLE-BLG-ECL-194940 move early and late together. A third star could explain the timing. Its most useful consequence is a prediction that can be tested with a spectrograph.')
fig('waves','Each dot estimates the phase of the twice-orbital variation in one season. Positive shifts indicate later eclipses. Curves show fits to all displayed seasons. The vertical bars represent local errors only.')
h('What the observations support')
para('In 22 OGLE-III and IV seasons, a sinusoid plus a line gives a 5.91-year cycle. Adding four earlier seasons gives 5.86 years for a circular light-time orbit and 5.83 for an eccentric one. Removing one season at a time puts the latter between 5.80 and 5.86 years. Separate fits to the two halves of the binary orbit follow the trend with correlations of 0.94 and 0.96. They use the same observations.')
h('A test independent of eclipse timing')
para('Four versions of the model predict that the binary’s centre-of-mass velocity should <b>rise by 15.1–15.2 km/s between July 2027 and July 2030</b>. This is conditional on the timing oscillation being orbital. Measure both stars at several phases of the 0.465-day inner orbit in each season. A much smaller change would challenge the model.')
h('The weaker comparison')
para('BLG-280041 shows an apparent 8.9-year cycle. Its evidence weakens considerably under correlated noise. The published timing tables for both binaries still need a complete cross-match.',10.2)
end([('Seasonal measurements',base+'extend/season_0.csv'),('Velocity predictions',base+'extend/velocities.csv'),('Timing fits',base+'extend/orbits.csv')])
page(2,'PLANETS','A test of the TrES-2 b decay claim','At the proposed central decay rate, a clock calibrated on Kepler misses the later TESS measurements by 74.1 seconds in weighted RMS. A constant period misses them by 16.5 seconds.')
fig('timing','The horizontal line extrapolates a Kepler-only fit. Orange curves impose a proposed change and refit epoch and period using Kepler. Each green point groups transits from one TESS sector.')
h('Why the reference clock matters')
para('Biswas et al. (2024, Table 6) report −5.68 ± 1.81 milliseconds per year. Our joint fit to 444 transit windows gives +1.18 ± 0.76 ms/year. Extra error floors give +1.14 ± 1.23. The data do not establish expansion. The full published ephemeris remains within about 21 seconds of observations in sectors 80–82. Those three sectors alone cannot settle the issue.')
h('Could the missions have different offsets?')
para('Imposing the published curvature favours a +65.9 ± 11.7 second TESS shift. Sixteen comparison planets give a pooled step of +11 seconds with a conditional 95% interval from −4.5 to +26.5. The estimate assumes their net drift averages to zero. Target-specific errors and historical ground-based timing differences remain open.')
h('A known effect recovered')
para('For HAT-P-7 b, integrating the velocity trend reported by Yang et al. (2025) reduces the TESS timing error from 260.3 to 9.86 seconds. Their work also used transit observations.',10.2)
end([('Planet results',base+'ephemerides/README.md'),('Biswas et al.', 'https://arxiv.org/abs/2409.12069'),('Yang et al.','https://arxiv.org/abs/2505.07927'),('Offset controls',base+'extend/common_clock.csv')])
page(3,'PHOTOMETRY','A second signal is stronger in blue','In OGLE-GD-ECL-001749, the weaker component of a 0.94055-day waveform is visible in Gaia. Its colour helps identify the source of the variability.')
fig('colour','Gaia measurements after subtracting the primary variation and the stronger secondary component. Positive values mean dimming. Lines join fitted model projections at the measured phases.')
h('The independent exposures')
para('The closest Gaia source, DR3 5241466285787840000, lies 0.14 arcseconds from the OGLE position. We removed 70 OGLE observations in the Gaia interval. The additional waveform still reduced the cross-validated error on 48 Gaia G measurements from 1.49% to 0.51%. This is a retrospective interpolation. The frequency search had already identified the target.')
h('How large is the difference?')
para('The projected semi-amplitude is <b>0.800% in blue and 0.336% in red</b>. The blue-minus-red contrast is 0.464 percentage points. In 12,000 resamples of paired four-day groups, its central 95% range is 0.245–0.672 points. Passband effects and the assumed primary waveform can affect the estimate.')
h('Why we have kept the source unresolved')
para('Spots, pulsation or light from another star can produce colour differences. In five other close pairs, adding a neighbour’s period improved predictions in both directions. Obtain resolved photometry and spectra across both periods before proposing a bound multiple.',10.2)
end([('Gaia evidence',base+'sourcecheck/README.md'),('Colour fits',base+'sourcecheck/color.csv'),('Neighbour checks',base+'extend/pairs.csv')])
page(4,'GEOMETRY','An eclipse test in the 1990s','The direction of closest approach in an eccentric binary can rotate. A model fitted to OGLE predicts the earlier separation between the eclipses of LMC-07352 in both MACHO colours.')
fig('history','Left, fit the eclipse gap independently in two parts of each MACHO series. Crosses are predictions from OGLE. Right, refit the joint model after removing each occupied 500-day interval.')
h('More than two cycles of coverage')
para('The earliest accepted MACHO blue observation to the last TESS mean covers 32.75 years. The mean red gap is 0.46867 ± 0.00208 orbital cycles, compared with a prediction of 0.46943. Blue gives 0.47070 ± 0.00236, compared with 0.47046. Both differences are smaller than 0.001 cycles. The two colours share many observing nights.')
h('Sensitivity to incomplete observations')
para('The combined fit to 5,886 OGLE and 609 MACHO points gives a 15.20-year rotation period. The 23 omission fits range from 15.16 to 15.23 years. That range describes data removal only. Blending, changing stellar profiles and the chosen orbital model can introduce additional errors.')
h('A future check')
para('At HJD 2461700 the model predicts an eclipse separation near 0.4606 orbital cycles. Measuring both minima would test this prediction. Earlier observations of LMC-14013 and SMC-02454 are less consistent with the proposed revisions.',10.2)
end([('Historical comparison',base+'history/README.md'),('Joint fits',base+'extend/combined.csv'),('Omissions',base+'extend/removals.csv')])
page(5,'EVIDENCE','When a good fit forecasts poorly','Across three disjoint sets of selected binaries, continued curvature lost to a refitted constant period more often than it won. The period change measured in one interval can reverse in another.')
fig('reversals','The plot follows the nearest continuous phase across seasons. Among 69 sources selected for strong early curvature, 34 changed sign between OGLE-III and IV.')
h('Tests on later measurements')
para('The constant-period forecast beat continued curvature for <b>1,762 of 2,402</b> stars in one disk sample, 204 of 351 in a second survey and 610 of 645 in an earlier disk split. Freezing the last phase correction improved the first two panels but failed on the third. Catalogue periods and selection retain some information from the full observations.')
h('How strong is the best cycle?')
para('For BLG-194940, only 4 of 8,192 simulated panels with three-year correlated noise produced an equally strong maximum across 63 systems. With OGLE-IV alone, 410 of 8,192 did so across 61 systems. For BLG-280041 that later count is 4,893. The controls omit the initial target selection and cannot establish discovery probabilities.')
h('Scope and credit')
para('The main screens covered 433,736 OGLE IDs and 436,396 light curves. We also analysed known planet timings and ran 4,096 transit injections. Ritvik Nayak set the research goals. AI performed the analysis and writing. Credit OGLE, MACHO, ESA/Gaia/DPAC, NASA Kepler and TESS, and MAST. The linked methods give full acknowledgements and limitations.',9.9)
end([('Full research note',repo+'/blob/main/ARCHIVE.md'),('Methods and data',base+'extend/README.md'),('Hajdu et al. I','https://arxiv.org/abs/1903.00674'),('Hajdu et al. II','https://arxiv.org/abs/2110.02391')])
page(6,'CROSS-CHECK','Do the two eclipses move together?','We split each binary’s observations into two sets on opposite sides of the orbit. In BLG-194940 the two sets independently favour a timing cycle close to six years.')
fig('agreement','Each point compares the shifts in a single observing season. We removed the mean separately for each half and each survey. The diagonal marks equality. Both axes use minutes.')
h('A shared change in timing')
para('For BLG-194940 the 14 OGLE-IV pairs have a correlation of 0.985. The standard deviation of the average shift is 11.04 minutes. Half the difference varies by only 0.96 minutes. This favours a common timing shift over a process that simply moves the two eclipses in opposite directions. The earliest four pairs agree less well.')
h('Stress test of the velocity forecast')
para('We searched each side separately over 2.2–25 years, with a distinct timing zero for each survey. Including or excluding the oldest observations, varying the baseline and fitting circular or eccentric orbits gives periods between 5.78 and 5.93 years. The corresponding 2027–2030 velocity rises range from <b>14.3 to 17.1 km/s</b>. These are alternative fits to shared data.')
h('What remains unresolved')
para('The two halves of BLG-280041 also move together. A real change in a binary’s internal period can shift both eclipses even without a distant companion. Correlation alone cannot distinguish that process from light travel time. An independent velocity measurement can.',10.2)
end([('Paired timing shifts',base+'extend/split_pair.csv'),('Separate fits',base+'extend/split_fit.csv'),('Observation plan',base+'extend/velocities.csv')])
c.save()
