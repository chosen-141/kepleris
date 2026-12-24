"""Plot archived quarter summaries with vector axes and data marks."""
from pathlib import Path
import csv
import math

ROOT = Path(__file__).parent
target = "5395645"
def load(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


def figure():
    rows = [r for r in load("quarters.csv") if r["kepid"] == target and r["role"] == "test"]
    controls = load("controls.csv")
    series = sorted(set(r["kepid"] for r in controls))
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="800" height="475" viewBox="0 0 800 475">',
           '<title>KIC 5395645 prediction gains and near-three-day amplitudes</title>',
           '<rect width="800" height="475" fill="white"/>',
           '<g font-family="DejaVu Sans,sans-serif" font-size="12" fill="#17354b">']
    def label(x,y,text,anchor="start",weight="normal"):
        out.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-weight="{weight}">{text}</text>')
    def line(x,y,u,v,color="#d2dbe3"):
        out.append(f'<path d="M{x} {y}L{u} {v}" stroke="{color}"/>')
    def pos(q):
        return 100 + (int(q)-1)*41
    label(20,25,"A    KIC 5395645   /   Second-half residual sum of squares removed (%)",weight="bold")
    for level in range(0,21,5):
        line(80,198-7*level,776,198-7*level)
        label(70,202-7*level,level,"end")
    for r in rows:
        x = pos(r["q"])
        for key,delta,color in [("predict_gain",-11,"#00718b"),("sap_predict_gain",1,"#d4692c")]:
            h = 700*float(r[key])
            out.append(f'<rect x="{x+delta}" y="{198-h:.2f}" width="10" height="{h:.2f}" fill="{color}"/>')
    for q in range(1,18):
        label(pos(q),215,str(q),"middle")
    for x,color,name in [(500,"#00718b","PDCSAP"),(609,"#d4692c","SAP")]:
        out.append(f'<rect x="{x}" y="36" width="11" height="11" fill="{color}"/>')
        label(x+16,46,name)
    label(20,254,"B    Semiamplitude near 3 days (% of median flux, logarithmic axis)",weight="bold")
    def amp(pct):
        return 280-38*math.log10(float(pct))
    for level in (1,.1,.01,.001,.0001):
        y = round(amp(level))
        line(80,y,776,y)
        label(70,y+4,level,"end")
    for k in series:
        color = "#00718b" if k==target else "#989eaa"
        points = " ".join(f'{pos(r["q"])},{amp(r["b_pct"]):.2f}' for r in controls if r["kepid"]==k)
        out.append(f'<polyline points="{points}" stroke="{color}" fill="none" stroke-width="2"/>')
    label(300,304,"KIC 5395645",weight="bold")
    label(410,352,"Four same-channel controls")
    for q in range(1,18):
        label(pos(q),451,str(q),"middle")
    label(425,469,"Kepler quarter","middle")
    out.append("</g></svg>")
    (ROOT/"validation.svg").write_text("\n".join(out)+"\n")


if __name__ == "__main__":
    figure()
