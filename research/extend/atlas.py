"""Build the interactive timing section from compact, rounded plotting data."""
import pandas as pd,json,re
from pathlib import Path
from glob import glob
def payload():
    rows=[]
    seasons=pd.concat([pd.read_csv(p)for p in glob('season_*.csv')])
    q=pd.read_csv('orbits.csv').query("degree==1 and test=='all'")
    for i,(tag,p) in enumerate([('194940',.4654535),('280041',.3709233)]):
        d=seasons[seasons.name.str.endswith(tag)&(seasons.era!='4V')].sort_values('day')
        f=pd.read_csv('forecast'+str(i)+'.csv').query("degree==1 and day<=11000")
        series=[]
        for e in (True,False):
            a=f[f.eccentric==e].iloc[::3]
            r=q[q.name.str.endswith(tag)&(q.eccentric==e)].iloc[0]
            series.append(dict(years=round(r.period,2),amp=round(r.seconds),points=[[j.day,round(j.delay*p*1440,2)] for j in a.itertuples()]))
        rows.append(dict(tag=tag,series=series,data=[[int(j.era[0]),round(j.day,1),int(j.count),round(j.delay*p*1440,2),round(j.error*p*1440,2)] for j in d.itertuples()]))
    return json.dumps(rows,separators=(',',':'))
page="""<!-- archive begin -->
<style>
#archive{padding:44px 0 36px;border-bottom:1px solid var(--line)}
#archive h1{margin:18px 0;letter-spacing:-.04em;line-height:1.04;font-size:clamp(36px,5vw,70px)}
#archive .lede{color:#c6d4e3;max-width:68ch;font-size:1.08rem}
#archive .timebox{display:grid;grid-template-columns:235px 1fr;align-items:center;gap:4%;margin:30px 0 22px}
#archive .timebox>*{min-width:0}
#archive label{display:block;font-size:13px;margin:12px 0 5px;color:#aabfd0}
#archive select{width:100%;color:#f2f7fb;background:#101d2b;border:1px solid #38516b;border-radius:6px;padding:10px 8px;font-size:14px}
#archive #wavePeriod{font:500 41px Georgia,serif;color:#81e0ca;display:block;margin:18px 0 4px}
#archive .details{font-size:14px;color:#a9bdd4;margin:.35rem 0 0}
#archive svg{width:100%;display:block;overflow:visible}
#archive .chartRule{display:flex;justify-content:space-between;gap:10px;flex-wrap:wrap;font-size:.86rem;color:#c3d5e5}
#archive .chartRule b{font-weight:500}
#archive .note{margin-top:6px;min-height:2.6em;font-variant-numeric:tabular-nums;color:#c6d4e3;font-size:.92rem}
#archive circle{cursor:pointer;outline:none}
#archive circle:focus,#archive circle:hover{stroke:#fff;stroke-width:3}
#archive .links{display:flex;gap:12px 25px;flex-wrap:wrap;margin-top:22px;font-size:.92rem}
#archive .links a{color:#8ee0ce;text-decoration:underline;text-underline-offset:4px}
@media(max-width:760px){#archive .timebox{display:block;margin:14px 0}#archive .chartRule{margin-top:26px}#archive #wavePeriod{font-size:34px}#archive{padding:30px 0}}
</style>
<section class="wrap" id="archive">
<div class="overline">ORBITAL TIMING &nbsp; / &nbsp; OGLE II–IV</div>
<h1>When eclipses run early and late</h1>
<p class="lede">Two known binaries toward the Galactic bulge show recurring shifts in eclipse time. A distant companion could change how far the light travels. Changes on the stars themselves can also shift the measured timing.</p>
<div class="timebox"><div>
<label for="waveID">Binary</label><select id="waveID"><option value="0">OGLE-BLG-ECL-194940</option><option value="1">OGLE-BLG-ECL-280041</option></select>
<label for="waveModel">Timing model</label><select id="waveModel"><option value="0">Eccentric orbit</option><option value="1">Circular orbit</option></select>
<output id="wavePeriod"></output><p class="details" id="waveScale"></p>
<p id="waveCaveat" class="details"></p>
</div>
<div><div class="chartRule"><span>Timing shift in minutes</span><span><b style="color:#ffb984">● II</b> &nbsp; <b style="color:#a0bcff">● III</b> &nbsp; <b style="color:#78e0c2">● IV</b> &nbsp; ─ Model</span></div>
<svg id="waveClock" role="group" aria-label="Seasonal eclipse timing shifts. Select a point for details."></svg>
<div id="wavePoint" class="note" aria-live="polite"></div></div></div>
<p class="details">Positive values mean later than the catalogue clock. Each dot estimates the phase of the twice-per-orbit variation in one season. The curve uses all displayed seasons. Local errors omit uncertainty in the model and stellar variability.</p>
<div class="links"><a href="https://github.com/chosen-141/kepleris/blob/main/ARCHIVE.md">Read the ten findings</a><a href="https://github.com/chosen-141/kepleris/tree/main/research/extend">Data and code</a><a href="https://github.com/chosen-141/kepleris/blob/main/research/ephemerides/README.md">Planet timing tests</a><a href="#crosscheck">Explore changing eclipse gaps ↓</a></div>
</section>
<script>
(()=>{
const records=DATASET,by=id=>document.getElementById(id),svg=by('waveClock'),target=by('waveID'),model=by('waveModel');
function draw(){
 const record=records[+target.value],fit=record.series[+model.value],width=Math.max(286,Math.round(svg.getBoundingClientRect().width)),height=width<520?244:306;
 svg.setAttribute('viewBox','0 0 '+width+' '+height);
 by('wavePeriod').textContent=fit.years.toFixed(2)+' years';
 by('waveScale').textContent='Fitted cycle across '+record.data.length+' seasons. Projected light time scale of '+fit.amp+' seconds.';
 by('waveCaveat').textContent=+target.value?'The apparent cycle weakens under correlated noise.':'Both halves of the orbit show a similar timing pattern. The cause remains open.';
 const x=u=>39+(u-300)*(width-56)/10800,y=v=>12+(36-v)*(height-58)/60;
 let parts=[];
 for(let v=-20;v<=30;v+=10)parts.push('<path stroke="'+(v?'#27374a':'#607990')+'" d="M36 '+y(v)+' H'+(width-12)+'"/><text x="27" y="'+(y(v)+4)+'" text-anchor="end">'+v+'</text>');
 for(let u=1000;u<=10500;u+=width<450?3000:2000)parts.push('<text x="'+x(u)+'" y="'+(height-24)+'" text-anchor="middle">'+u+'</text>');
 parts.push('<text text-anchor="middle" x="'+(width/2)+'" y="'+(height-3)+'">HJD − 2450000 (days)</text>');
 parts.push('<path stroke="#dee8f4" fill="none" stroke-width="1.7" d="M'+fit.points.map(p=>x(p[0])+','+y(p[1])).join(' L')+'"/>');
 const describe=p=>'OGLE '+['','','II','III','IV'][p[0]]+' · Day '+p[1]+' · '+p[2]+' readings · '+(p[3]>0?'+':'')+p[3]+' ± '+p[4]+' min';
 for(const p of record.data){
   const c=['','','#ffb984','#a0bcff','#78e0c2'][p[0]];
   parts.push('<path stroke="'+c+'" stroke-width="2" d="M'+x(p[1])+' '+y(p[3]+p[4])+' V'+y(p[3]-p[4])+'"/><circle role="button" tabindex="0" aria-label="'+describe(p)+'" cx="'+x(p[1])+'" cy="'+y(p[3])+'" r="'+(width<520?4:5.2)+'" fill="'+c+'" stroke="#101a26"/>');
 }
 svg.innerHTML='<g fill="#abc2d9" font-size="12" font-family="system-ui">'+parts.join('')+'</g>';
 const show=p=>by('wavePoint').textContent=describe(p);
 show(record.data.at(-1));
 svg.querySelectorAll('circle').forEach((c,i)=>{for(const event of ['click','focus','pointerenter'])c.addEventListener(event,()=>show(record.data[i]));c.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();show(record.data[i]);}}});
}
model.onchange=target.onchange=draw;window.addEventListener('resize',draw);draw();
})();
</script>
<!-- archive end -->"""
if __name__=='__main__':
    f=Path('../../docs/index.html')
    s=re.sub('<!-- archive begin -->.*?<!-- archive end -->\n','',f.read_text(),flags=re.S)
    s=s.replace('class="skip" href="#crosscheck"','class="skip" href="#archive"').replace('<nav><a href="#crosscheck">Timing','<nav><a href="#archive">Timing')
    s=s.replace('<main>\n','<main>\n'+page.replace('DATASET',payload())+'\n',1)
    f.write_text(s)
