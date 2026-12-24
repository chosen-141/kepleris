"""Render the phase and pulse curves directly from the numeric tables."""
import csv
from pathlib import Path
import argparse

p=argparse.ArgumentParser()
p.add_argument('--output',default=Path(__file__).parent,type=Path)
out=p.parse_args().output
profiles=list(csv.DictReader((out/'profiles.csv').open()))
pulses=list(csv.DictReader((out/'pulses.csv').open()))
svg=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1040 370" font-family="sans-serif" font-size="14" fill="#213d59">',
     '<title>Phase reversal in TIC 206327797 and two large pulses on other targets</title>',
     '<rect width="100%" height="100%" fill="#f3f7fa"/>']


def label(x,y,s,size=14,anchor='start',color='#213d59'):
    svg.append(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{color}">{s}</text>')


def panel(x,w,title,subtitle,xmin,xmax,ymin,ymax,xticks,yticks,xlabel):
    def X(z):
        return x+w*(z-xmin)/(xmax-xmin)
    def Y(z):
        return 282-186*(z-ymin)/(ymax-ymin)
    label(x,28,title,18)
    label(x,53,subtitle)
    for i in yticks:
        svg.append(f'<path d="M{x},{Y(i)}h{w}" stroke="#b6c9d7"/>')
        label(x-8,Y(i)+5,str(i)+'%',13,'end')
    for i in xticks:
        label(X(i),304,str(i),13,'middle')
    label(x+w/2,328,xlabel,14,'middle')
    def curve(points,key,color,left):
        coords=' '.join(f'{X(a):.1f},{Y(b):.1f}' for a,b in points)
        svg.append(f'<polyline fill="none" stroke="{color}" stroke-width="2.5" points="{coords}"/>')
        label(x+left,81,key,14,'start',color)
    return curve


left=panel(60,430,'Which minimum is deeper?','TIC 206327797  •  Median corrected residual',
           0,1,-6,5,[0,.25,.5,.75,1],[-6,-4,-2,0,2,4],'Phase at 0.223864155 days')
for i,(key,c) in enumerate([('S1','#7d8fa8'),('S29','#c7582c'),('S95','#069579'),('S105','#203e7c')]):
    left([(float(r['phase']),float(r[key])/1e4) for r in profiles],key,c,100*i)
right=panel(579,425,'How quickly does the excess decay?','Corrected increase over the pre-event median',
            -10,60,-5,820,[-10,0,10,20,30,40,50,60],[0,200,400,600,800],'Minutes from peak')
for i,(tic,c) in enumerate([('197960398','#203e7c'),('124494465','#c7582c')]):
    right([(float(r['minutes']),float(r['pct'])) for r in pulses if r['tic']==tic and
           -10.1<=float(r['minutes'])<=60.1],f'TIC {tic}',c,205*i)
label(60,355,'Phase zero at BTJD 4179.71850043. Curves show four of seven sectors. Pulse lines connect available two-minute measurements.',13)
(out/'events.svg').write_text('\n'.join(svg+['</svg>'])+'\n')
