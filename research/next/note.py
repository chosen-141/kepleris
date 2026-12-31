"""Typeset the four-page review note from the frozen charts."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import simpleSplit
from pathlib import Path
import os
from PIL import Image
V=Path(os.environ['V'])
for key,face in [('body','Sans'),('bold','Sans-Bold'),('title','Serif')]:
    pdfmetrics.registerFont(TTFont(key,'/usr/share/fonts/truetype/dejavu/DejaVu'+face+'.ttf'))
dest=Path(os.getenv('NOTE','KEPLERIS-Eclipses.pdf'))
c=Canvas(str(dest),pagesize=(612,792))
c.setTitle('KEPLERIS | Changing eclipse gaps in OGLE and TESS')
c.setAuthor('KEPLERIS · AI-assisted archival analysis')
navy='#102E42';blue='#225E87';grey='#526678';green='#007566'
def txt(x,y,string,size=10,face='body',color=navy):
    c.setFillColor(HexColor(color));c.setFont(face,size)
    c.drawString(x,792-y,string)
    assert x+pdfmetrics.stringWidth(string,face,size)<595,(string,x,size)
def page(k,label,title):
    global y
    txt(44,37,'K E P L E R I S     /     '+label.upper(),9,'bold',green)
    txt(514,37,'0'+str(k)+'    /    04',9,'bold',grey)
    c.setStrokeColor(HexColor('#a9bfcb'));c.line(44,742,568,742)
    txt(44,83,title,23,'title')
    txt(44,764,'Research note    /    Archival analysis    /    Preliminary, not peer reviewed',8.2,'body',grey)
    txt(469,764,'Evidence and code',8.4,'bold',blue)
    c.linkURL('https://github.com/chosen-141/kepleris/blob/main/NEXT.md',(457,20,571,43))
    y=110
def para(t,size=10.5,color=navy):
    global y
    for line in simpleSplit(t,'body',size,521):
        txt(44,y,line,size,'body',color);y+=size*1.46
    y+=7
def head(t):
    global y
    y+=6;txt(44,y,t,12,'bold',green);y+=20
def plot(name):
    global y
    f=V/(name+'.png')
    w,h=Image.open(f).size
    hh=550*h/w
    c.drawImage(str(f),31,792-y-hh+6,550,hh)
    y+=hh+8
def table(x,rows):
    global y
    for i,row in enumerate(rows):
        c.setFillColor(HexColor('#143950' if i==0 else '#eaf2f5' if i%2 else '#f6f9fa'))
        c.rect(44,792-y-6,524,21,fill=1,stroke=0)
        for j,v in enumerate(row):txt(x[j],y,v,9.2,'bold' if i==0 else 'body','#ffffff' if i==0 else navy)
        y+=21
    y+=10
def end():
    print('body end',y,flush=True)
    assert y<755
    c.showPage()
page(1,'Timing tests','A four-hour shift between eclipses')
para('In OGLE-BLG-ECL-116892 the second eclipse moved from 58.21% to 47.40% of a 1.62738-day orbit. This shortens the interval by 4.22 hours over 21.7 years. In OGLE-SMC-ECL-04686, later observations favor an orbital rotation period near 47 years over a published estimate of 29.8 years.',11.1)
plot('prediction')
head('A prediction that crossed the midpoint')
para('For BLG-116892, a model trained on OGLE data before HJD 2458400 predicted the gap would shrink below half an orbit. The timing fits in three TESS sectors used the catalogue period and let the eclipse centres move. The two later sectors also agree with independent late OGLE data on the direction of change.')
table([55,153,262,365,466],[['TESS sector','Day¹','Prediction','Measured','Local error'],['39','9375','50.18%','50.11%','0.06 pp'],['91','10786','47.53%','47.50%','0.05 pp'],['92','10816','47.48%','47.40%','0.12 pp']])
para('¹ Day is the mean time minus JD 2450000. TESS times are approximately converted to the OGLE convention. Errors are local two-day cluster estimates in percentage points. The timing differences are much larger than the residual clock conversion error.',9.1,grey)
end()
page(2,'Model comparison','Could a different orbit fit the data?')
para('An eccentric binary can have unequally spaced eclipses. If the ellipse rotates, the two eclipse times can move in opposite directions. The time for this rotation is the apsidal period U. A direct geometric calculation provides a check on the simpler timing fits.')
head('SMC-04686 is the clearest period revision to test')
para('Hong et al. (2015) reported U = 29.8 ± 2.3 years. We fixed U at that central value and refitted the other parameters, then let U vary in a second fit. Both used only early OGLE I-band observations. On 1,664 later measurements the relative-flux RMS fell from 0.0444 to 0.0160. TESS independently favors the longer cycle.')
table([55,234,346,457],[['Fit or measurement','U (years)','Gap¹','Late I RMS'],['Published U held fixed','29.8','43.66%','0.0444'],['Free U, early OGLE','47.81','52.88%','0.0160'],['TESS, sectors 94–96','—','52.84%','—']])
para('¹ Forecasts are at day 10900. The TESS measurement is centred on day 10894 with a local error of 0.47 percentage points. A wider fixed-width search yielded 52.9%, with a central 95% block-resampling range of 51.9–53.7%.',9.3,grey)
head('How the fits change under other assumptions')
table([55,192,316,448],[['System','All OGLE I','Stress range','Published U'],['BLG-116892','76.24 yr','73.91–76.56 yr','Not established'],['SMC-04686','46.78 yr','46.64–48.51 yr','29.8 ± 2.3 yr'],['SMC-02454','43.13 yr','42.73–43.79 yr','95 ± 6 yr'],['SMC-05247','47.68 yr','47.25–47.87 yr','92 ± 3 yr']])
para('The ranges cover omitted 500-day blocks, changing eclipse depths and an optional quadratic timing term. They are sensitivity ranges, not confidence intervals. The 02454 and 05247 TESS timings are ambiguous. The latter shows a displaced secondary image.',9.3,grey)
head('A way to falsify the model')
para('Near HJD 2461700 the SMC-04686 fit predicts a gap around 50.2%. Resolved observations of both minima in multiple colours would test this forecast. A spectroscopic orbit would provide an independent check of eccentricity and orientation. The model uses spherical discs and simplified limb darkening. It omits tidal deformation and tertiary dynamics.')
end()
page(3,'Other fields','Which timing changes repeat?')
plot('turns')
head('The Magellanic Clouds')
para('TESS records a change from 53.54% to 47.70% in OGLE-LMC-ECL-07352. The independent OGLE prediction was 53.60% to 47.42%. The near 15-year cycle merits a full physical solution. Zasche et al. (2020) had already reported apsidal motion for LMC-14013. There, the late TESS value of 30.9% falls below a prior KEPLERIS all-I prediction of 31.8%.')
head('Two Galactic disk reversals')
para('The gap rose and then fell in GD-004850. In GD-005577 it fell and then rose. Leaving out the latest TESS group, the trial curves predicted 54.78% and 51.08%, versus 54.67% and 50.95% measured. Quadratic curves are also competitive. Five points per system cannot uniquely determine the cycle lengths.')
head('How the targets entered the analysis')
para('The bulk Galactic screen used 337,140,593 quality-filtered measurements. Of 1,093,094 OGLE IDs with repeated data, 674,369 had a successful periodic fit in at least one interval. Follow-up was selective. These tests reuse archival observations and target choices informed by the full catalogue. No population-wide false-alarm rate is inferred.',9.8,grey)
end()
page(4,'Source checks','What else could produce the signal?')
plot('two')
head('Two periods do not establish a bound quadruple')
para('GD-000259 is a recovery. Zasche et al. (2019) list the same coordinates as GD-ECL-00259 and give a second period of 0.6449106 days. Its two clocks remain visible in TESS. Gaia lists a neighbour only 1.06 arcseconds from the target position. The primary fold shows phase drift at the catalogue period.')
para('GD-001749 shows additional modulation at 2.12641 cycles per day in OGLE and all eight TESS sectors. Folding at twice its recurrence period shows alternating depths. Pulsation, rotation or unresolved orbital modulation remain possible. Resolve both sources before interpreting the extra signal.')
head('Sources and scope')
para('Data from the OGLE Collection of Variable Stars, NASA TESS via MAST and Gaia DR3. See the linked repository for the catalogue papers, input hashes and per-sector tests. References include Hong et al. (2015, AJ 150, 1 and 2016, MNRAS, doi 10.1093/mnras/stw955) and Zasche et al. (arXiv 1910.07108 and 2008.08362).',9.7,grey)
para('This is an AI-produced archival analysis for KEPLERIS. The project owner requested the study. Independent human verification, publication priority and a complete literature search remain open. No new planet or previously unknown physical system is confirmed.',9.7,grey)
end()
c.save()
