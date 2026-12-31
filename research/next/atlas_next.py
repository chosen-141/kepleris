"""Embed measured and modeled points without a network dependency."""
from pathlib import Path
import re
p=Path('../../docs/index.html')
s=re.sub('<!-- timing start -->.*?<!-- timing end -->\\n?', '',p.read_text(),flags=re.S)
html='''<!-- timing start -->
<style>
#crosscheck{padding:44px 0 32px;border-bottom:1px solid var(--line)}
#crosscheck h1{font-size:clamp(37px,4.7vw,65px);line-height:1.09;max-width:18em;margin:15px 0}
#crosscheck .introText{color:#c3cfe0;max-width:72ch;font-size:1.09rem}
#crosscheck .measure{display:grid;grid-template-columns:1fr 2fr;gap:4%;margin:31px 0 20px;align-items:center}
#crosscheck .measure>div{min-width:0}
#crosscheck select{width:100%;color:var(--ink);padding:10px 12px;background:#121e2d;border:1px solid #3e5870;border-radius:4px;margin:7px 0 14px}
#crosscheck .chartBox{padding:15px 18px 12px;background:linear-gradient(140deg,#101f30,#0c1622);border:1px solid #243952;border-radius:8px}
#crosscheck svg{display:block;width:100%;overflow:visible}
#crosscheck .chartBox p,#crosscheck label,#crosscheck small{font-size:.87rem;color:#b4c5d8}
#gapRead{font-variant-numeric:tabular-nums;color:#93e9dc;font-weight:600;font-size:1.33rem;line-height:1.27;margin:2px 0 12px}
#crosscheck .chartBox .keybox{display:flex;gap:10px 21px;flex-wrap:wrap;align-items:center;font-size:.89rem}
#crosscheck input[type=checkbox]{vertical-align:middle;accent-color:#72ead7;width:16px;height:16px}
#crosscheck input[type=range]{width:100%;accent-color:#ffbb83;margin:9px 0 4px}
#crosscheck .nextlinks{display:flex;flex-wrap:wrap;gap:8px 24px;align-items:center}
#crosscheck .nextlinks a{font-size:.95rem}
#crosscheck .nextlinks a:first-child{color:#87e9d9}
#gapNote{line-height:1.55;margin-bottom:10px;color:#dce6f2}
#gapReadout{min-height:1.7em;color:var(--ink)!important;font-variant-numeric:tabular-nums}
#crosscheck .detail{margin-top:18px;color:#abbcd1;max-width:90ch;font-size:.88rem}
@media(max-width:950px){header nav{flex-wrap:wrap;gap:5px 14px}}@media(max-width:780px){#crosscheck .measure{grid-template-columns:1fr;gap:14px;margin-top:20px}#crosscheck .chartBox{padding:10px}#crosscheck{padding-top:26px}}
</style>
<section class="wrap" id="crosscheck">
<div class="overline">STELLAR TIMING &nbsp; / &nbsp; OGLE + TESS</div>
<h1>Two eclipses, a changing gap</h1>
<p class="introText">In one binary toward the Galactic bulge, the second eclipse now arrives about four hours earlier relative to the first. Follow the measurements from the ground and from space.</p>
<div class="measure">
<div>
<label for="gapTarget">Compare 14 systems</label><select id="gapTarget"></select>
<div id="gapRead"></div>
<p id="gapNote"></p><small id="gapRule"></small>
</div>
<div class="chartBox">
<div class="keybox"><span style="color:#9dd6fc">● OGLE</span><span style="color:#ffb781">◆ TESS</span><label><input type="checkbox" id="gapFit" checked> Show models</label></div>
<svg id="gapGraph" role="img" aria-label="Time between eclipses as a fraction of an orbit"></svg>
<label for="gapTime">Inspect an observing interval</label><input type="range" min="0" step="1" id="gapTime">
<p id="gapReadout" aria-live="polite"></p>
</div>
</div>
<div class="nextlinks"><a href="https://github.com/chosen-141/kepleris/blob/main/NEXT.md">Read the evidence</a>
<a href="https://github.com/chosen-141/kepleris/blob/main/research/next/FIELDS.md">46 field records</a>
<a href="https://raw.githubusercontent.com/chosen-141/kepleris/main/research/next/track.csv">Timing CSV</a>
<a href="https://github.com/chosen-141/kepleris/blob/main/research/next/README.md">Methods</a>
<a href="https://github.com/chosen-141/kepleris/blob/main/research/newworlds/README.md">Known planet tests</a></div>
<p class="detail">These are catalogued systems. Some already have published measurements of orbital rotation. Selection used historical data. Bars show local timing precision and exclude uncertainty about the physical model and source identity.</p>
</section>
<script>
(()=>{const entries=WEBJSON,el=id=>document.getElementById(id),sel=el('gapTarget'),plot=el('gapGraph'),time=el('gapTime'),show=el('gapFit');
entries.forEach((r,i)=>sel.add(new Option(r.name,i)));
const draw=()=>{
const r=entries[+sel.value],a=r.points,k=+time.value,u=a[k],xvals=show.checked?r.curve:[],vals=a.map(q=>q[2]).concat(xvals.flatMap(q=>q[1])),top=Math.max(...vals),btm=Math.min(...vals),pad=(top-btm)*.12+.14,min=btm-pad,max=top+pad;
const W=Math.max(285,plot.clientWidth||600),H=W<455?219:275,L=W<455?39:49,B=H-39,R=W-17,T=34,X=t=>L+(t-r.fromDay)/(r.toDay-r.fromDay)*(R-L),Y=y=>B-(y-min)/(max-min)*(B-T);
plot.setAttribute('viewBox','0 0 '+W+' '+H);
const text=(x,y,txt,anchor='middle',color='#b7ccdf')=>'<text x="'+x+'" y="'+y+'" fill="'+color+'" font-size="12" text-anchor="'+anchor+'">'+txt+'</text>';
let s=text(0,21,'Eclipse gap (% of orbit)','start');
for(let i=0;i<=4;i++){let v=min+(max-min)*i/4,y=Y(v);s+='<path stroke="#273e53" d="M'+L+' '+y+'H'+R+'"/>'+text(L-8,y+4,v.toFixed(1),'end')}
const step=(r.toDay-r.fromDay)/(W<450?3:5),unit=step>2000?3000:step>1000?2000:1000;
for(let t=Math.ceil(r.fromDay/unit)*unit;t<=r.toDay;t+=unit)s+=text(X(t),B+16,t);
s+=text((L+R)/2,H-2,'Julian date − 2,450,000');
xvals.forEach(([period,ys],j)=>{s+='<polyline fill="none" stroke="'+(j?'#bdabc8':'#71dfcc')+'" stroke-width="2" stroke-dasharray="'+(j?'6 4':'none')+'" points="'+ys.map((y,i)=>(L+i*(R-L)/(ys.length-1)).toFixed(2)+','+Y(y).toFixed(2)).join(' ')+'"/>'});
a.forEach(([v,t,g,e],i)=>{let x=X(t),y=Y(g),c=v==='OGLE'?'#9dd6fc':'#ffb781';s+='<g data-row="'+i+'" style="cursor:pointer"><path stroke="'+c+'" stroke-width="1.5" d="M'+x+' '+Y(g-e)+'V'+Y(g+e)+'"/><circle cx="'+x+'" cy="'+y+'" r="8.5" stroke="'+(i===k?'white':'none')+'" fill="transparent"/>'+(v==='OGLE'?'<circle cx="'+x+'" cy="'+y+'" r="4" fill="'+c+'"/>':'<path d="M'+x+' '+(y-5)+'l5 5 -5 5 -5 -5Z" fill="'+c+'"/>')+'</g>'});
plot.innerHTML=s;
el('gapNote').textContent=r.description;
el('gapRead').textContent=a[0][2].toFixed(1)+'% → '+a.at(-1)[2].toFixed(1)+'% of one orbit';
el('gapRule').textContent=show.checked?r.source+' · '+xvals[0][0].toFixed(1)+' yr trial in green'+(xvals.length>1?' · '+xvals[1][0]+' yr constraint dashed':''):'Only measurements shown';
el('gapReadout').textContent=u[0]+'  ·  Day '+u[1].toFixed(0)+'  ·  '+u[2].toFixed(2)+'%  ·  '+(u[2]*r.p*.24).toFixed(2)+' hours';
};
const reset=()=>{time.max=entries[+sel.value].points.length-1;time.value=time.max;draw()};
sel.onchange=reset;time.oninput=show.onchange=draw;
plot.onclick=e=>{const g=e.target.closest('[data-row]');if(g){time.value=g.dataset.row;draw()}};
window.addEventListener('resize',draw);reset()})();
</script>
<!-- timing end -->'''.replace('WEBJSON',Path('web.json').read_text().strip())
s=s.replace('<main>\n','<main>\n'+html+'\n',1)
s=s.replace('href="#explore">Skip to data','href="#crosscheck">Skip to data').replace('<nav><a href="#cycles">Cycles','<nav><a href="#crosscheck">Timing</a><a href="#cycles">Cycles')
s=s.replace('When does the second eclipse arrive?','Explore 69 Magellanic systems')
s=s.replace('<p>If two stars follow','<p>Published work includes <a href="https://arxiv.org/abs/2008.08362">LMC-14013</a>. The earlier timing fits below are preserved for comparison.</p>\n<p>If two stars follow') if 'Published work includes' not in s else s
p.write_text(s)
