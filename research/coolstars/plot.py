"""Draw compact SVGs directly from the measured data."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from diagnostics import LARGE, ROOT, data


def draw(cache, source, out):
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1030 724" '
           'font-family="Arial,sans-serif" font-size="14" fill="#1e3853">',
           '<title>TESS sector 104 • Brightenings, overlapping apertures and a known planet</title>',
           '<rect width="100%" height="100%" fill="#f5f8fb"/>']
    blue, red = '#22669b', '#be501d'

    def label(x,y,text,size=14,anchor='start',color='#1e3853'):
        svg.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" text-anchor="{anchor}">{text}</text>')

    def line(x,y,u,v,color='#d5e0e6',stroke=1):
        svg.append(f'<path d="M{x:.1f} {y:.1f}L{u:.1f} {v:.1f}" stroke="{color}" stroke-width="{stroke}"/>')

    def path(points, color):
        xy = ' '.join(f'{x:.1f},{y:.1f}' for x,y in points)
        svg.append(f'<polyline points="{xy}" fill="none" stroke="{color}" stroke-width="2.25"/>')

    def dot(x,y,color):
        svg.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{color}"/>')

    stars = pd.read_csv(ROOT/'cohort.csv').set_index('tic')
    label(32,35,"TESS  /  Sector 104",23)
    label(32,61,"Brightness change from the pre-event median (%)")
    for i, (name,color) in enumerate([('Corrected',blue),('Aperture',red)]):
        x = 752+i*132
        line(x,55,x+23,55,color,3)
        label(x+30,60,name)
    for j, (tic,time) in enumerate(LARGE.items()):
        origin = 70+500*j
        label(origin,101,f"TIC {tic}   ·   BTJD {time:.6f}",17)
        _, a, good, _ = data(cache/stars.loc[tic,'search'])
        t = (a['TIME']-time)*1440
        m = good & (t>=-20.1) & (t<=100.1)
        span = 320 if j == 0 else 160
        for n in range(5):
            y = 310-45*n
            label(origin-9,y+4,n*span//4,13,'end')
            line(origin,y,origin+420,y)
        for n in range(7):
            x = origin+70*n
            label(x,337,n*20-20,13,'middle')
            line(x,130,x,320)
        for key, color in [('PDCSAP_FLUX',blue),('SAP_FLUX',red)]:
            f = a[key]
            pct = 100*(f[m]/np.median(f[good & (t > -60) & (t < -12)])-1)
            path(zip(origin+70+3.5*t[m], 310-180*pct/span),color)
        label(origin+210,359,"Minutes from measured peak",14,"middle")
    line(30,393,1000,393)
    label(35,429,"Two overlapping apertures",20)
    label(35,456,"Excess light in TIC 117874958 divided by TIC 117874959")
    values = pd.read_csv(source/'overlap.csv')
    for i in range(5):
        x = 164+80*i
        line(x,478,x,620,blue if i==2 else '#d5e0e6')
        label(x,642,i*.5,13,'middle')
    for i, row in enumerate(values[values.pre_minutes==60].itertuples()):
        y = 498+50*i
        label(35,y+4,f'{row.btjd:.5f}',14)
        line(164+row.shifted_low*160,y,164+row.shifted_high*160,y,red,3)
        dot(164+row.ratio*160,y,red)
    label(35,667,"Rows give BTJD. Bars span the middle 95% after adding")
    label(35,689,"paired control fluctuations. Blue marks equal excess.")
    label(545,429,"TOI-244 b  /  sensitivity to quality cuts",20)
    label(545,456,"Strongest corrected-light box period (days)")
    grid = pd.read_csv(source/'toi_grid.csv')
    for j,wd in enumerate([.3,.6,1.2]):
        x = 680+118*j
        label(x+44,493,f'{wd:g} d',13,'middle')
        for i,g in enumerate([0,30,60,120]):
            p = grid[(grid.flux=='PDCSAP_FLUX') & (grid.window_days==wd) &
                     (grid.guard_samples==g)].iloc[0].period
            y = 504+32*i
            color = blue if abs(p-7.397216)<.01 else red
            svg.append(f'<rect x="{x}" y="{y}" width="98" height="29" fill="{color}"/>')
            label(x+49,y+20,f'{p:.5f}',14,'middle','white')
            if j==0:
                label(x-13,y+20,f'{g} samples',13,'end')
    label(545,667,"Rows give the guard on each side of a flag. Columns give")
    label(545,689,"median windows. Blue matches the listed 7.397216 days.")
    svg.append('</svg>')
    out.write_text('\n'.join(svg)+'\n')


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('cache', type=Path)
    p.add_argument('--output', type=Path, default=ROOT)
    a = p.parse_args()
    draw(a.cache, a.output, a.output/'observations.svg')
