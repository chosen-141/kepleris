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
    ["TESS targets",format(summary.stars)],
    ["Light curves",format(summary.curves)],
    ["Injections",format(summary.injections)],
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
