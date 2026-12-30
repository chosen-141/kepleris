"""Populate a self-contained section of the public atlas. Run after atlas.py."""
from pathlib import Path
import csv,json,re
read=lambda f:list(csv.DictReader(open(f+'.csv')))
turns=read('turn2');group=[]
for r in read('rotations'):
    values=[r['name'],float(r['P']),float(r['U']),float(r['lo']),float(r['hi']),float(r['ec']),float(r['es'])]
    rows=[[round(float(a['t'])),round(float(a['sep']),5),round(float(a['se']),5),a['block'][:2]]for a in turns if a['good']=='True' and a['name']==r['name']]
    group.append(values+[rows])
rapid=[[float(r[k]) for k in ('a','b','e_or_q0','omega_or_slope','U')]for r in read('orbit14013')if r['label']=='eccentric' and int(r['omit'])<0]
rapid_points=[[round(float(r['t'])),float(r['sep']),float(r['se']),r['block'][:2]]for r in read('sparse_times')if r['name']=='OGLE-LMC-ECL-14013' and r['k']=='2' and r['good']=='True']
html='''<!-- clocks start -->
<style>
#cycles{padding:34px 0 24px;color:var(--ink);border-bottom:1px solid var(--line)}
#cycles h1{font-size:clamp(30px,4vw,54px);line-height:1.09;letter-spacing:-.035em;max-width:19em;margin:14px 0}
#cycles p{max-width:76ch;line-height:1.56}
#cycles .split{display:grid;grid-template-columns:minmax(185px,1fr) minmax(0,2.2fr);align-items:center;gap:2.4rem;margin:16px 0}
#cycles select{padding:10px;color:#eef5ff;background:#152739;max-width:100%;font-size:1rem;border:1px solid #4b687e;border-radius:5px}
#cycles .big{font-size:36px;letter-spacing:-.032em;color:#72ead7;line-height:1.2}
#cycles label{display:block;margin:10px 0;font-size:14px}
#cycles input[type=checkbox]{width:18px;height:18px;vertical-align:middle;margin:0 .4rem 0 0;accent-color:#72ead7}
#cycles label{cursor:pointer}
#cycles input[type=range]{width:100%;accent-color:#72ead7;margin:0}
#cycles svg{width:100%;height:auto;display:block}
#cycles .caption{font-size:14px;color:#b4c6d9;margin:8px 0}
#cycles .inline{display:flex;gap:1em;align-items:center;flex-wrap:wrap}
@media(max-width:740px){#cycles .split{grid-template-columns:1fr;gap:12px}#cycles .big{font-size:30px}}
</style>
<section id="cycles" class="wrap">
<div class="overline">OBSERVING THE MAGELLANIC CLOUDS &nbsp; / &nbsp; 69 SYSTEMS</div>
<h1>When does the second eclipse arrive?</h1>
<p>If two stars follow a slightly eccentric orbit, a slow turn of that orbit can change the gap between their eclipses. Compare measurements across filters or <a href="#rapid">inspect the 17-hour shift in OGLE-LMC-ECL-14013</a>.</p>
<div class="split">
<div>
<label for="turnStar">Select an OGLE system</label><select id="turnStar"></select>
<p id="turnRate"></p>
<div class="inline"><label><input type="checkbox" id="turnV" checked> Show V measurements</label></div>
<label for="turnDay" id="turnDayLabel"></label><input type="range" min="10460" max="13200" step="10" value="11700" id="turnDay">
<p id="turnTest" class="caption" aria-live="polite"></p>
</div>
<div>
<svg id="turnChart" role="img" viewBox="0 0 690 322" aria-label="Phase gap measured between eclipses over time"></svg>
<p class="caption" id="turnKey"></p>
<p id="turnNote" class="caption"></p>
</div>
</div>
<p class="caption">Each point summarizes many observations. Error bars show fit sensitivity. The projected curve assumes a single repeating cycle. Short coverage can leave that cycle poorly constrained.</p>
<div class="inline"><a href="https://github.com/chosen-141/kepleris/blob/main/ACCELERATIONS.md">Read the investigation ↗</a>
<a href="https://github.com/chosen-141/kepleris/blob/main/research/accelerations/rotations.csv">Forecast table ↗</a>
<a href="#resolved">Kepler and Hubble ↓</a></div>
</section>
<script>(()=>{const models=MODELJSON, special=RAPIDJSON;
const el=id=>document.getElementById(id),sel=el('turnStar'),slider=el('turnDay'),show=el('turnV');
models.forEach((v,i)=>sel.add(new Option(v[0],i)));
sel.add(new Option('OGLE-LMC-ECL-14013 · study',models.length));
const specific=()=>{if(location.hash==='#rapid'){sel.selectedIndex=models.length;draw();el('cycles').scrollIntoView()}};
window.addEventListener('hashchange',specific);document.querySelector('#cycles a[href="#rapid"]').onclick=()=>setTimeout(specific,0);
function eccentric(t,z){
 const [a,b,e,w,U]=z,om=w+2*Math.PI*(t-6000)/(365.25*U);
 const d=f=>{const E=Math.atan2(Math.sqrt(1-e*e)*Math.sin(f),e+Math.cos(f)),h=(E-e*Math.sin(E)-f)/(2*Math.PI);return h-Math.round(h)};
 return .5+d(1.5*Math.PI-om)-d(.5*Math.PI-om)
}
function draw(){
 const star=sel.selectedIndex===models.length;
 show.parentElement.style.display=star?'none':'block';
 el('turnKey').textContent=star?'● I measurements · Dotted line includes 85 later I measurements. Shading marks extrapolation from the early fit.':'● I measurements · ◆ V checks · Green line fitted to I · Shading marks extrapolation.';
 const [name,p,U,lo,hi,C,S,rows]=star?['OGLE-LMC-ECL-14013',2.2730841,special[0][0][4],0,0,0,0,special[1]]:models[sel.selectedIndex],day=+slider.value;
 const f=t=>{if(star)return eccentric(t,special[0][0]);let x=2*Math.PI*(t-6400)/365.25/U;return .5+C*Math.cos(x)+S*Math.sin(x)},nn=v=>v.toFixed(3);
 let range=Math.max(star?.243:.025,Math.hypot(C,S)*1.23,...rows.map(([t,y,e])=>Math.abs(y-.5)+e+.003));
 let X=t=>73+(t-2000)*.052,Y=v=>143-112*(v-.5)/range;
 let text=(x,y,label,anchor='middle',color='#b2c9dc')=>'<text font-size="17" x="'+x+'" y="'+y+'" fill="'+color+'" text-anchor="'+anchor+'">'+label+'</text>';
 let g='<rect fill="#122334" x="'+X(star?9000:10456)+'" y="16" width="'+(670-X(star?9000:10456))+'" height="248"/>';
 for(let i=-2;i<=2;i++){let y=.5+i*range/2;g+='<path stroke="'+(i?'#243b4e':'#7596ad')+'" d="M73 '+Y(y)+'H670"/>'+text(63,Y(y)+6,nn(y),'end')}
 for(let t=2500;t<=12500;t+=2500)g+=text(X(t),288,t);
 g+=text(370,316,'HJD − 2450000')+text(73,17,'Gap in orbital cycles','start');
 let path=''; for(let t=2000;t<=13400;t+=30)path+=(path?'L':'M')+X(t)+','+Y(f(t));
 g+='<path fill="none" stroke="#72ead7" stroke-width="2.8" d="'+path+'"/>';
 if(star){
 let p='';for(let t=2000;t<=13400;t+=30)p+=(p?'L':'M')+X(t)+','+Y(eccentric(t,special[0][1]));
 g+='<path fill="none" stroke="#ffb781" stroke-width="2" stroke-dasharray="5 4" d="'+p+'"/>';
}
for(let [t,y,e,k] of rows){let v=k==='4V';if(v&&!show.checked) continue;
 let col=v?'#ffb781':'#e5f1ff',x=X(t),yy=Y(y);
 g+='<g transform="translate('+x+','+yy+')" fill="'+col+'" stroke="'+col+'"><title>'+k+' · '+t+' · '+nn(y)+' ± '+nn(e)+'</title><path d="M0 '+(-112*e/range)+'V'+112*e/range+'" stroke-width="2"/>'+(v?'<path d="M0 -6L6 0L0 6L-6 0Z"/>':'<circle r="4.7"/>')+'</g>'}
 g+='<path stroke="#97bce1" stroke-dasharray="4 4" d="M'+X(day)+' 20V263"/><circle r="6" fill="#0c1826" stroke="#72ead7" stroke-width="3" cx="'+X(day)+'" cy="'+Y(f(day))+'"/>';
 el('turnChart').innerHTML=g;
 el('turnRate').innerHTML='<span class="big">'+U.toFixed(2)+' yr</span><br>Trial timing cycle<br><span class="caption">Orbit '+p.toFixed(5)+' days</span>';
 el('turnDayLabel').textContent='Predict at HJD '+(2450000+day);
 el('turnTest').textContent='Predicted gap '+nn(f(day))+' cycles, or '+(p*f(day)*24).toFixed(2)+' hours.';
 if(star){
 el('turnRate').innerHTML='<span class="big">17.18 h</span><br>Decrease in the gap<br><span class="caption">Orbit 2.27308 days</span>';
 el('turnTest').textContent='At this date, the early fit predicts '+(p*f(day)*24).toFixed(2)+' h and the updated fit predicts '+(p*eccentric(day,special[0][1])*24).toFixed(2)+' h.';
 el('turnNote').textContent='Seven measured gaps. The apparent rotation cycle shifts from 59.0 to 51.7 years when later data enter the fit. Only part of a cycle has been observed.';
 return;
}
let nv=rows.filter(a=>a[3]==='4V').length;
 el('turnNote').textContent=(nv?nv+' V estimates available. ':'No V interval passed the cuts. ')+'Trial periods within Δχ² of 9 span '+lo.toFixed(1)+' to '+hi.toFixed(1)+' years'+(hi>=99.99?' (grid limit).':'.');
}
sel.onchange=slider.oninput=show.onchange=draw;draw();specific()})();</script>
<!-- clocks end -->'''.replace('RAPIDJSON',json.dumps([rapid,rapid_points])).replace('MODELJSON',json.dumps(group,separators=(',',':')))
p=Path('../../docs/index.html');s=p.read_text()
s=re.sub(r'<!-- clocks start -->.*?<!-- clocks end -->\n?','',s,flags=re.S)
s=s.replace('<main>\n','<main>\n'+html+'\n').replace('NEW · MAGELLANIC CLOUDS','OGLE AND TESS').replace('Timing evidence, Kepler-100 and cadence tests','Earlier timing study and updates').replace('href="#resolved">Eclipses','href="#cycles">Cycles')
p.write_text(s)
