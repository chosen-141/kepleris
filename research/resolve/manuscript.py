from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.styles import ParagraphStyle
from reportlab.platypus import Paragraph
from pathlib import Path
import os
for name,file in [('body','DejaVuSans'),('heavy','DejaVuSans-Bold'),('serif','DejaVuSerif'),('boldserif','DejaVuSerif-Bold')]:
    pdfmetrics.registerFont(TTFont(name,'/usr/share/fonts/truetype/dejavu/'+file+'.ttf'))
pdfmetrics.registerFontFamily('body',normal='body',bold='heavy')
C=canvas.Canvas(os.environ.get('PAPER','KEPLERIS-Eclipse.pdf'),pagesize=(595,842))
C.setTitle("Locating the eclipses near KIC 2569880")
C.setAuthor("KEPLERIS | AI-generated research note")
navy='#102d45'; teal='#00786d';muted='#456377';gray='#deeaed';rust='#ad4429'
web='https://github.com/chosen-141/kepleris/tree/main/research/resolve'
def text(x,y,msg,size=10,font='body',col=navy,right=False):
    C.setFillColor(HexColor(col));C.setFont(font,size)
    (C.drawRightString if right else C.drawString)(x,y,msg)
def line(y):
    C.setStrokeColor(HexColor('#c5d4d9'));C.setLineWidth(.7);C.line(42,y,553,y)
def page(n,section):
    text(42,804,'K E P L E R I S',10,'heavy',teal)
    text(553,804,section.upper(),8.5,'heavy',muted,True)
    line(791);line(47)
    text(42,30,'AI-generated research note   /   For independent review',8.3,'body',muted)
    text(553,30,'KIC 2569880     •     '+str(n)+' / 3',8.3,'heavy',teal,True)
def paragraph(y,s,size=10.2,leading=15,color=navy,x=42,w=511):
    z=Paragraph(s,ParagraphStyle('body',fontName='body',fontSize=size,leading=leading,textColor=HexColor(color)))
    _,h=z.wrap(w,850);z.drawOn(C,x,y-h)
    return y-h
def title(y,label):text(42,y,label,15,'boldserif');return y-12
def table(y,rows,places):
    for j,row in enumerate(rows):
        if not j or j%2==0:
            C.setFillColor(HexColor(navy if not j else '#eff5f6'));C.rect(42,y-6,511,22,fill=1,stroke=0)
        for k,(s,x) in enumerate(zip(row,places)):text(x,y+1,s,8.7,'heavy' if not j else 'body',('#ffffff' if not j else navy),k>0)
        y-=22
    return y
def link(x,y,label,url):
    text(x,y,label,9.3,'heavy',teal)
    C.linkURL(url,(x,y-3,x+pdfmetrics.stringWidth(label,'heavy',9.3),y+11),relative=0)
page(1,'Observational astronomy   /   Counterpart analysis')
text(42,750,'Locating the eclipses near',26,'boldserif')
text(42,716,'KIC 2569880',26,'boldserif')
text(43,685,'EVIDENCE FROM KEPLER, HUBBLE ACS AND CFHT MEGAPRIME',9.4,'heavy',teal)
y=paragraph(663,'<b>A faint star 1.5″ northeast of the bright Gaia counterpart is the most likely source of the known 0.51323-day eclipses.</b> Hubble resolves this star within 0.06″ of the Kepler prediction. Ground-based images show it fading at the expected times. This result changes the favored host in our analysis. Discovery priority remains open.',10.6,15.4)
print('page1 intro',y)
C.drawImage(str(Path(os.environ.get('RESOLVE','cache'))/'evidence.png'),33,174,width=529,height=413.56)
y=paragraph(166,'<b>Figure 1.</b> A–B show two Hubble F814W images with the Kepler prediction circled. North is up, east is left. C maps the predicted eclipse signal in CFHT pixels. D compares Kepler’s waveform with ground observations in four filters. E moves the measurement around the bright star. F measures artificial neighbors on 44 control stars. Only the light loss is plotted in C, so the bright star sits at the cross.',9.1,13,muted)
print('page1 caption',y)
link(42,70,'Measurement tables and analysis code',web);link(349,70,'Interactive telescope comparison','https://chosen-141.github.io/kepleris/#resolved')
C.showPage()
page(2,'Methods   /   Three observing systems')
text(42,748,'From a Kepler pixel to one star',22,'boldserif')
y=paragraph(721,'Sanjayan et al. (2023) reported variability near KIC 2569880 in the field of NGC 6791. The question here is which star eclipses. In a crowded field, the bright star in a nearly 4″ Kepler pixel can contribute most of the steady light while a faint neighbor produces nearly all the change.')
y=title(y-30,'1   Predict a sky position and eclipse times')
y=paragraph(y,'Across 1,316 usable Kepler windows in Q1–4 and Q13, both alternating minima point northeast of Gaia DR3 2051294629893394176. We used the position RA 290.217617°, Dec +37.857684° as a prediction. The prediction and waveform share Kepler data. The Hubble and CFHT observations come from separate instruments.')
y=paragraph(y-10,'At t in BKJD (BJD in TDB minus 2,454,833), take the fractional part of (t − 850) × 1.94843773363 − 0.00184185. Minima occur near phases 0.25 and 0.75. Normalize 35-day portions of the IRIS light curve by the second-harmonic amplitude, fold and smooth the 160-bin median profile. Keep its phase and shape fixed for the CFHT test.')
y=title(y-28,'2   Resolve the predicted neighbor')
y=paragraph(y,'We registered charge-transfer-corrected ACS images against proper-motion-propagated Gaia positions. Between 60 and 113 reference stars yielded median plate residuals of 0.002–0.004″. The 2013 F475W exposure missed the location in a detector gap. Hubble observed outside the minima. Its contribution is positional.')
y=table(y-26,[['ACS frame','Band','MJD','Separation','Prediction gap','Rate (e⁻/s)'],['jcau96cbq','F814W','56521.331','1.488″','0.057″','57.4'],['jexu15unq','F814W','59837.335','1.514″','0.049″','55.2'],['jexu15urq','F606W','59837.344','1.515″','0.048″','40.1']],[50,193,283,366,464,542])
y=paragraph(y+4,'Separation is from the bright star. Rates use four-pixel-radius apertures. The 2022 F814W position is RA 290.217600°, Dec +37.857685°. Quoted digits aid reproduction. Plate residuals alone understate total positional uncertainty.',9.2,13,muted)
y=title(y-26,'3   Find where light disappears')
y=paragraph(y,'Of 290 requested CFHT cutouts, 275 arrived and 83 passed registration and reference checks. We used barycentric mid-exposures and fitted both stars against empirical reference profiles. We modeled derivatives of the bright profile and a background plane, then removed the median false response on field stars. A separate 0.05″ grid search with free position places the optical maximum 0.95″ east and 1.10″ north of the bright center. Subtracting nightly means shifts the north component to 1.15″.')
print('page2',y);C.showPage()
page(3,'Results   /   Limits and independent checks')
text(42,748,'What survives a change of test?',22,'boldserif')
y=paragraph(722,'In 64 optical measurements over seven nights, the faint-to-bright ratio tracks the Kepler profile at r = 0.910 after passband offsets are removed. Removing nightly filter means gives r = 0.781. Including 19 noisy ultraviolet points gives r = 0.263. None of the ultraviolet exposures sampled the prescribed minimum window. The optical subset was chosen after inspection.')
y=table(y-29,[['CFHT filter','Observations','Near minima','Measured loss','Fitted peak loss'],['g','23','5','30%','50%'],['r','26','7','29%','48%'],['i','5','1','20%','49%'],['z','10','4','36%','46%']],[50,232,334,435,542])
y=paragraph(y+3,'Measured loss compares average flux ratios inside and outside the minimum window. The fitted peak uses the Kepler template. A common fractional depth gives 46.9 ± 2.6% with night jackknifing, versus 52.8 ± 3.9% for a mirrored-aperture extraction. Calibration uncertainty is additional.',9.2,13.3,muted)
y=title(y-28,'Checks against false associations')
for s in ['<b>Time transfer.</b> Fit brightness and amplitude using 40 pre-Kepler frames only. Relative to per-filter means, squared error on 24 later g and r frames falls by 75.5% for the faint-to-bright ratio. It rises 8.4% for the normalized bright star. This retrospective split covers just two later nights. The template itself uses the full Kepler record.',
'<b>Alternative phases.</b> Four of 4,000 common phase shifts including the nominal one did as well. No independent night shifts among 100,000 trials matched the optical correlation. With ultraviolet data, 1,108 did. Only four nights dominate the information. A conservative sign test on seven night contributions gives 5 of 128. These are conditional comparisons.',
'<b>Artificial sources.</b> In 2,334 star–frame pairs we planted a constant neighbor and one with variable flux on the same background. None of 44 usable constant series reached the measured amplitude. Shared profiles, correlated errors and omitted extra shot noise limit this check.',
'<b>Other observations.</b> The unresolved ZTF series shows weak dimming. A phase shift matches or exceeds the template correlation 463 times in 4,000. Relative proper motion from two Hubble epochs is sensitive to masking. Physical association with the bright star is unknown.']:
    y=paragraph(y,s,9.7,13.8)-10
y=title(y-16,'Next observation')
y=paragraph(y,'Refresh the eclipse ephemeris, then obtain subarcsecond red images across both minima and adjacent maxima. Compare the two components using a separate reduction. A further unresolved blend at the fainter position is still possible.',9.8,14)
print('page3',y)
link(42,71,'Sanjayan et al. (2023)','https://arxiv.org/abs/2303.07422')
link(208,71,'Inputs and survey credits',web+'#reproduction-and-credits')
link(405,71,'Kepler prediction','https://github.com/chosen-141/kepleris/tree/main/research/stamps')
C.save()
