"use strict";
const $ = selector => document.querySelector(selector);
const repo = "https://github.com/chosen-141/kepleris/blob/main/";
for (const link of document.querySelectorAll("[data-path]")) link.href = repo + link.dataset.path;
const format = (value, decimals = 0) => Number.isFinite(value)
  ? value.toLocaleString("en-US", {maximumFractionDigits: decimals}) : "—";
function element(tag, text, parent) {
  const node = document.createElement(tag);
  node.textContent = text;
  parent.append(node);
  return node;
}
function metrics(parent, rows) {
  parent.replaceChildren();
  for (const [title, value] of rows) {
    const pair = element("div", "", parent);
    element("dt", title, pair);
    element("dd", value, pair);
  }
}
async function read(path) {
  const response = await fetch(path);
  if (!response.ok) throw Error(path + " " + response.status);
  return response.json();
}

// Data values enter the document as text or finite numeric SVG coordinates.
const axisName = {
  light: ["Time (BTJD)", "Relative flux (ppm)"],
  fold: ["Hours from transit centre", "Relative flux (ppm)"],
  power: ["Trial period (days)", "BLS S/N (nominal)"],
  event: ["Time (BTJD)", "Flux change (%)"]
};
function ticks(lo, hi, target) {
  const raw = (hi - lo) / target;
  const scale = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].find(n => scale * n >= raw) * scale;
  const out = [];
  for (let i = Math.ceil(lo / step); i <= Math.floor(hi / step); ++i) {
    out.push([i * step, String(Number((i * step).toPrecision(9)))]);
  }
  return out;
}
class Plot {
  constructor(container, reset) {
    this.box = container;
    this.reset = reset;
    if (reset) reset.onclick = () => this.draw(this.data);
    new ResizeObserver(() => { if (this.shown && this.width!==container.clientWidth) this.draw(this.shown); }).observe(container);
  }
  load(title, kind, pairs) {
    this.kind = kind;
    this.title = title + " · " + axisName[kind].join(" / ");
    this.data = pairs.filter(([x,y]) => Number.isFinite(x) && Number.isFinite(y))
      .sort((a,b) => a[0]-b[0]);
    this.draw(this.data);
  }
  draw(pts) {
    this.shown = pts;
    this.box.replaceChildren();
    if (this.reset) this.reset.disabled = this.data === pts;
    if (pts.length < 2) {
      this.box.textContent = "Insufficient data for this plot.";
      return;
    }
    const width = this.width = this.box.clientWidth;
    if (!width) return;
    const height = 254, left = width < 400 ? 54 : 67, right = width - 22, top = 34, bottom = height - 46;
    const [xLabel,yLabel] = axisName[this.kind];
    const x0 = pts[0][0], x1 = pts.at(-1)[0];
    let y0 = Infinity, y1 = -Infinity;
    for (const [,y] of pts) { y0 = Math.min(y0,y); y1 = Math.max(y1,y); }
    const pad = (y1-y0)*.07 || 1;
    y0 -= pad;
    y1 += pad;
    const X = x => left + (x - x0) / (x1 - x0 || 1) * (right-left);
    const Y = y => bottom - (y - y0) / (y1 - y0) * (bottom-top);
    const svg = document.createElementNS("http://www.w3.org/2000/svg","svg");
    const add = (tag, props, text="") => {
      const node = document.createElementNS(svg.namespaceURI,tag);
      for (const k in props) node.setAttribute(k,props[k]);
      node.textContent = text;
      svg.append(node);
      return node;
    };
    svg.setAttribute("viewBox", [0,0,width,height].join(" "));
    svg.setAttribute("role","img");
    svg.setAttribute("tabindex","0");
    svg.setAttribute("aria-label",this.title+". Arrow keys inspect samples. Escape resets.");
    this.box.append(svg);
    add("title",{},this.title);
    add("rect",{width,height,fill:this.kind==="event"?"#090e17":"#0e1622"});
    const text = (x,y,label,anchor="middle") => add("text",{
      x,y,fill:"#b7c4d3","text-anchor":anchor,"font-family":"monospace","font-size":10.5
    },label);
    const line = (x1,y1,x2,y2,stroke="#293748") => add("line",{x1,x2,y1,y2,stroke});
    for (const [n,s] of ticks(x0,x1,Math.max(3, Math.floor((right-left)/68)))) {
      line(X(n),top,X(n),bottom);
      text(Math.min(width-s.length*3.3,X(n)),bottom+19,s);
    }
    for (const [n,s] of ticks(y0,y1,5)) {
      line(left,Y(n),right,Y(n),n===0?"#49637a":"#293748");
      text(left-8,Y(n)+4,s.length>8?n.toExponential(1):s,"end");
    }
    text(2,14,yLabel,"start");
    text((left+right)/2,height-2,xLabel);
    const color = this.kind==="event"?"#ffb781":"#9dd6fc";
    if (this.kind==="power") {
      const d = pts.map(([x,y])=>X(x).toFixed(2)+","+Y(y).toFixed(2)).join(" ");
      add("polyline",{points:d,stroke:color,fill:"none","stroke-width":1.35});
    } else {
      // Individual points preserve observation gaps and uneven sampling.
      const d = pts.map(([x,y])=>"M"+X(x).toFixed(2)+" "+Y(y).toFixed(2)+"h.01").join("");
      add("path",{d,stroke:color,"stroke-width":pts.length>300?3:4.2,"stroke-linecap":"round",opacity:.89});
    }
    const selection = add("rect",{y:top,height:bottom-top,width:0,fill:"#9dd6fc35"});
    const marker = line(left,top,left,bottom,color);
    const dot = add("circle",{r:4,stroke:color,fill:"#090e17"});
    const tip = element("div","",this.box);
    tip.className = "tip";
    tip.setAttribute("aria-live","polite");
    let index = -1, start = null;
    function hide() {
      marker.style.display = dot.style.display = "none";
      tip.hidden = true;
      selection.setAttribute("width",0);
    }
    function show(i) {
      index = i;
      const [x,y] = pts[i], px = X(x), py = Y(y);
      marker.style.display = dot.style.display = "";
      marker.setAttribute("x1",px);
      marker.setAttribute("x2",px);
      dot.setAttribute("cx",px);
      dot.setAttribute("cy",py);
      tip.hidden = false;
      tip.textContent = "x   "+Number(x.toPrecision(9))+"\ny   "+Number(y.toPrecision(6));
      tip.style.left = Math.max(0,px+tip.offsetWidth+12>width?px-tip.offsetWidth-10:px+10)+"px";
      tip.style.top = Math.min(height-tip.offsetHeight, Math.max(0,py-30))+"px";
    }
    const position = e => Math.max(left,Math.min(right,e.clientX-svg.getBoundingClientRect().left));
    const inspect = e => {
      const px = position(e);
      let nearest = 0;
      for (let i=1; i<pts.length; i++)
        if (Math.abs(X(pts[i][0])-px)<Math.abs(X(pts[nearest][0])-px)) nearest = i;
      show(nearest);
      if (start!==null && this.reset) {
        selection.setAttribute("x", Math.min(px,start));
        selection.setAttribute("width",Math.abs(px-start));
      }
    };
    hide();
    svg.onpointerdown = e => {
      svg.setPointerCapture(e.pointerId);
      start = position(e);
      inspect(e);
    };
    svg.onpointermove = inspect;
    svg.onpointerleave = e => { if (start===null && e.pointerType==="mouse") hide(); };
    svg.onpointercancel = () => { start = null; hide(); };
    svg.onpointerup = e => {
      const end = position(e), from = start;
      start = null;
      selection.setAttribute("width",0);
      if (from===null || !this.reset || Math.abs(end-from)<8) return;
      const subset = pts.filter(([x]) => X(x)>=Math.min(from,end) && X(x)<=Math.max(from,end));
      if (subset.length>1) this.draw(subset);
    };
    svg.onblur = hide;
    svg.onkeydown = e => {
      if (e.key==="Escape") { hide(); if (this.shown!==this.data) this.draw(this.data); }
      if (["ArrowLeft","ArrowRight"].includes(e.key)) {
        e.preventDefault();
        show(Math.max(0,Math.min(pts.length-1,index+(e.key==="ArrowLeft"?-1:1))));
      }
    };
    this.clear = hide;
  }
  save(name) {
    const svg = this.box.querySelector("svg");
    if (!svg) return;
    this.clear();
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)],{type:"image/svg+xml"}));
    a.download = name+"-"+this.kind+".svg";
    a.click();
    setTimeout(()=>URL.revokeObjectURL(a.href),30000);
  }
}

function survey({summary,benchmarks,targets}) {
  metrics($("#stats"),[
    ["Kepler stars screened",format(summary.screened)],
    ["Initial TESS targets",format(summary.stars)],
    ["Initial curves",format(summary.curves)],
    ["Initial injections",format(summary.injections)],
    ["New confirmations",format(summary.confirmed)]
  ]);
  for (const {method,trials,recovered} of benchmarks) {
    const row = element("div","",$("#bench"));
    row.className = "row";
    element("span",method,row);
    element("strong",format(recovered)+" / "+format(trials)+" · "+format(100*recovered/trials,1)+"%",row);
    const bar = element("meter","",$("#bench"));
    bar.max = trials;
    bar.value = recovered;
    bar.setAttribute("aria-label",method+" recovered");
  }
  $("#error").hidden = true;
  $("#browser").hidden = false;
  const plot = new Plot($("#chart"),$("#reset"));
  const options = document.querySelectorAll("[data-plot]");
  let current = null, kind = "light";
  const label = item => item.id+" · Sector "+item.sector;
  const captions = {
    light:"Hourly medians of detrended PDCSAP flux. BTJD is barycentric Julian date minus 2,457,000. Short events can be diluted.",
    fold:"Mean flux in five-minute bins within two durations of the fitted centre. Folding overlays events separated by the trial period.",
    power:"Showing the strongest of every ten grid points. BLS measures the fit of a repeating box-shaped dip at each trial period. Aliases, stellar variability and eclipses can also produce peaks."
  };
  function chart() {
    for (const b of options) b.setAttribute("aria-pressed",b.dataset.plot===kind);
    plot.load(label(current),kind,current[kind]);
    $("#save").disabled = plot.data.length<2;
    $("#caption").textContent = captions[kind];
  }
  for (const b of options) b.onclick = () => { kind = b.dataset.plot; chart(); };
  $("#save").onclick = () => plot.save(current.id+"-S"+current.sector);
  function select(item) {
    current = item;
    $("#target").textContent = label(item);
    $("#status").textContent = item.status;
    $("#evidence").hidden = !item.evidence?.startsWith("https://github.com/chosen-141/kepleris/");
    if (!$("#evidence").hidden) $("#evidence").href = item.evidence;
    $("#notes").textContent = item.notes;
    metrics($("#values"),[
      ["Period · d",format(item.period,5)],
      ["Epoch · BTJD",format(item.epoch,4).replaceAll(",","")],
      ["Duration · h",format(item.duration,3)],
      ["Depth · ppm",format(item.depth,1)],
      ["Transit S/N",format(item.snr,2)]
    ]);
    for (const b of $("#targets").children) b.setAttribute("aria-pressed", b.title===label(item));
    chart();
  }
  const normalize = id => id.toLowerCase().replace(/\s+/g,"");
  function search() {
    const sort = $("#sort").value;
    const found = targets.filter(t => normalize(t.id).includes(normalize($("#query").value)));
    found.sort((a,b) => sort==="id" ? a.id.localeCompare(b.id,"en",{numeric:true}) : b[sort]-a[sort]);
    $("#targets").replaceChildren();
    for (const item of found) {
      const button = element("button",item.id,$("#targets"));
      button.title = label(item);
      element("strong",sort==="score"?format(item.score,2):sort==="period"?format(item.period,3)+" d":format(item.snr,1),button);
      element("small","S"+item.sector+" · "+item.status,button);
      button.onclick = () => select(item);
    }
    $("#detail").hidden = !found.length;
    $("#count").textContent = found.length?found.length+" of "+targets.length+" records":"No matches. Try another TIC number.";
    if (found.length) select(found[0]);
    $("#targets").scrollTo(0,0);
  }
  $("#sort").onchange = search;
  $("#query").oninput = search;
  search();
}

read("data.json").then(survey).catch(error => {
  console.error(error);
  $("#error").hidden = false;
  $("#error").textContent = "The survey snapshot could not be loaded. Open the project over HTTP or consult the repository.";
});
read("focus.json").then(({points}) => {
  new Plot($("#eventPlot")).load("TIC 231090784 · Sector 1","event",points);
  const [time,peak] = points.reduce((a,b)=>a[1]>b[1]?a:b);
  $("#peak").textContent = "At BTJD "+time.toFixed(5)+", the brightest two-minute sample reached "+peak.toFixed(2)+"% above the sector median. The sharp rise gives way to a slower decline.";
}).catch(() => { $("#eventPlot").textContent = "Event samples unavailable."; });

read("rank.json").then(({eligible,rows}) => {
  $("#ranks").hidden = false;
  $("#rankSummary").textContent = "Of "+format(eligible)+" eligible stars, these "+rows.length+
    " had the most unusual photometric noise profiles. "+rows.filter(r=>r[3]).length+
    " have a published binary match.";
  function filter() {
    const query = $("#kic").value.replace(/kic|\s/gi,"");
    const match = $("#match").value;
    const body = $("#rows");
    body.replaceChildren();
    rows.forEach(([kic,score,ratio,eb],i) => {
      if (!String(kic).includes(query) || (match!=="all" && Number(match)!==eb)) return;
      const row = element("tr","",body);
      for (const value of [i+1,kic,score.toFixed(3),ratio,eb?"Yes":"No"]) {
        element("td",value,row);
      }
    });
    $("#tableWrap").scrollTop=0;
    $("#matches").textContent = body.rows.length+" of "+rows.length+" records";
  }
  $("#kic").oninput=filter;
  $("#match").onchange=filter;
  filter();
}).catch(() => { $("#rankSummary").textContent = "Open the rankings file for the Kepler results."; });

read("centers.json").then(rows => {
  const menu = $("#blendName"), plot = $("#blendPlot"), canvas = $("#clusterChart");
  const notes = {
    "6791-42":"Both eclipses point northeast of the bright star near KIC 2569880. Hubble resolves a star at that position, and CFHT measures the predicted fading. See the eclipse comparison above.",
    "6791-02":"The Kepler signal falls closer to the fainter star. Earlier coordinates favor the brighter one. The pair is only 0.7 arcsecond apart.",
    "6791-06":"Gaia independently records the same cycle on the neighboring source. The position agrees with observations published in 2007.",
    "6791-29":"The 7.07-hour signal follows a star four magnitudes fainter than the proposed red giant. An earlier ground survey located it there too.",
    "6791-39":"The signal falls on the fainter star seen in Hubble images. The stronger of its two maxima changes over time. The cause remains uncertain."
  };
  for (const r of rows) menu.add(new Option(r.name,r.id));
  menu.value = "6791-42";
  const text = (x,y,t,c="#9fbbcc",a="middle",size=14) =>
    `<text x="${x}" y="${y}" fill="${c}" text-anchor="${a}" font-size="${size}">${t}</text>`;
  const line = (x,y,u,v,c="#24364a") => `<path stroke="${c}" d="M${x} ${y}L${u} ${v}"/>`;
  const point = (x,y,fill,r=5) => `<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="#0b1925" stroke-width="1.25"/>`;
  function render() {
    const r=rows.find(v=>v.id===menu.value), isMap=plot.value==="map";
    let out="";
    if (isMap) {
      const X=v=>151-48*v, Y=v=>132-48*v;
      for (let i=-2;i<=2;i++) {
        out+=line(X(i),12,X(i),252)+line(31,Y(i),271,Y(i));
        out+=text(X(i),269,i)+text(15,Y(i)+5,i);
      }
      out+=text(151,290,"East (arcsec)");
      out+='<path d="M144 125l14 14m-14 0l14 -14" fill="none" stroke="#ffb781" stroke-width="3"/>';
      if (r.alt) out+=`<circle cx="${X(r.alt[0])}" cy="${Y(r.alt[1])}" r="13" stroke="#9dd6fc" stroke-width="2" fill="none"/>`;
      out+=text(301,35,"×   Published star","#ffb781","start",16);
      if(r.alt) out+=text(301,60,"○   Alternative star","#9dd6fc","start",16);
      out+=text(301,101,"QUARTER     OFFSET","#99afc8","start",13);
      const colors=["#6ae5c6","#f8d778","#c6b1ff","#93cafa","#f495b9"];
      r.q.forEach((q,i)=>{
        out+=point(X(r.dx[i]),Y(r.dy[i]),colors[i],5.5)+point(307,124+i*29,colors[i]);
        out+=text(323,129+i*29,"Q"+q,"#eff6fa","start",16)+text(474,129+i*29,Math.hypot(r.dx[i],r.dy[i]).toFixed(2)+"″","#eff6fa","end",16);
      });
    } else {
      const low=Math.min(...r.fold),high=Math.max(...r.fold);
      const X=t=>64+t*426,Y=v=>235-(v-low)/(high-low)*186;
      for(let i=0;i<5;i++) {
        const v=low+(high-low)*i/4;
        out+=line(64,Y(v),490,Y(v))+text(53,Y(v)+5,v.toFixed(1),"#9fbbcc","end")+text(X(i/4),258,i/4);
      }
      const coords = r.fold.map((v,i)=>[X((i+.5)/80),Y(v)]);
      out+=text(64,23,"Median IRIS flux  ×  1,000","#cee3ed","start",15);
      out+=`<polyline stroke="#80e4c8" stroke-width="1.8" fill="none" points="${coords.map(p=>p.join(",")).join(" ")}"/>`;
      coords.forEach(([x,y])=>{out+=point(x,y,"#80e4c8",3)});
      out+=text(275,287,"Cycle from BKJD 850");
    }
    canvas.innerHTML=out;
    canvas.setAttribute("aria-label",r.name+" "+plot.selectedOptions[0].text+". "+notes[r.id]);
    $("#blendInfo").textContent="KIC "+r.kic+"  /  "+r.period.toFixed(7)+" d";
    $("#finding").textContent=notes[r.id];
  }
  menu.onchange=plot.onchange=render;
  render();
}).catch(()=>{$("#finding").textContent="Position data unavailable. See the linked source table."});

read("resolved.json").then(d=>{
  const c=$("#hubble"), g=c.getContext("2d"), w=c.width;
  function display(i){
    const raw=atob(d.images[i]), n=Math.sqrt(raw.length), scale=n*(i===2?.05:1/32), px=w/scale;
    const buf=document.createElement("canvas");
    buf.width=n; buf.height=n;
    const t=buf.getContext("2d"), a=t.createImageData(n,n);
    for(let k=0;k<raw.length;k++)a.data.set([...d.palette[raw.charCodeAt(k)],255],4*k);
    t.putImageData(a,0,0);
    g.imageSmoothingEnabled=false;
    g.drawImage(buf,0,0,w,w);
    g.strokeStyle="#65ffdc";g.lineWidth=4;g.beginPath();
    g.arc(w/2-px*d.pred[0],w/2-px*d.pred[1],px*.32,0,2*Math.PI);g.stroke();
    g.strokeStyle="#fff";g.fillStyle="#fff";g.lineWidth=3;g.beginPath();
    if(i===2){
      g.moveTo(344,360);g.lineTo(376,360);g.moveTo(360,344);g.lineTo(360,376);
    }
    g.moveTo(32,675);g.lineTo(32+px,675);g.stroke();
    g.font="26px monospace";g.fillText('1″',32,654);g.fillText("N ↑",610,51);g.fillText("← E",610,88);
    g.font="bold 25px monospace";g.fillText(["ACS  /  2013","ACS  /  2022","CFHT  /  griz"][i],w-242,673);
    $("#stampNote").textContent=i===2
      ?"Light lost at the predicted times peaks 0.95″ east and 1.10″ north of the bright star (+). The ring marks Kepler’s prediction."
      :"Hubble F814W. The faint star lies "+d.offset[i].to_kepler.toFixed(3)+"″ from the center of the ring, Kepler’s prediction. The image was taken outside eclipse.";
  }
  function chart(i){
    const filter="griz"[i], m=d.curves[filter], svg=$("#lossView");
    const top=Math.ceil(2*Math.max(m.baseline,...m.points.map(x=>x[1]))+.2)/2;
    const X=v=>64+484*v,Y=v=>245-v*192/top;
    const el=(tag,attrs,txt,par=svg)=>{
      const obj=document.createElementNS("http://www.w3.org/2000/svg",tag);
      Object.entries(attrs).forEach(([key,x])=>obj.setAttribute(key,x));
      if(txt!=null)obj.textContent=txt;
      par.appendChild(obj);return obj;
    };
    svg.replaceChildren();
    const label=(x,y,txt,anchor="middle")=>el("text",{x,y,"text-anchor":anchor,fill:"#c4d4e2","font-size":16},txt);
    for(let j=0;j<=4;j++){
      el("path",{d:"M64 "+Y(top*j/4)+"h484",stroke:"#324153"});
      label(55,Y(top*j/4)+5,(top*j/4).toFixed(2),"end");label(X(j/4),268,j/4);
    }
    label(64,28,"Faint star’s light  /  bright star’s light (%)","start");
    label(305,294,"Fraction of a 12.32-hour orbit");
    el("polyline",{points:d.loss.map((v,j)=>[X(d.orbital_phase[j]),Y(m.baseline-m.depth*v)].join(",")).join(" "),fill:"none",stroke:"#86e2d2","stroke-width":2.6});
    m.points.forEach(([p,v,id,bk])=>{
      const a=el("circle",{cx:X(p),cy:Y(v),r:5.3,fill:"#ffb781",stroke:"#0b1018","stroke-width":1});
      el("title",{},id+" · BKJD "+bk+" · "+v.toFixed(3)+"%",a);
    });
    $("#lossNote").textContent=m.points.length+" orange points show CFHT "+filter+" measurements. The green line uses the timing and shape measured by Kepler, with brightness and amplitude fitted here. The fitted peak loss is "+Math.round(m.depth/m.baseline*100)+"% of the faint star’s light.";
  }
  for(const [id,paint] of [["views",display],["filters",chart]]){
    const buttons=document.querySelectorAll("#"+id+" button");
    buttons.forEach((b,i)=>b.onclick=()=>{
      buttons.forEach(a=>a.setAttribute("aria-pressed",String(a===b)));paint(i);
    });
    paint(1);
  }
}).catch(()=>{$("#stampNote").textContent="The telescope data could not be loaded. Open the linked research report for the measurements."});
