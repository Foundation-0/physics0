"""A scalable work–precision figure. Every point links to the local data in a title."""
import csv
import math
from pathlib import Path


def read(path):
    with open(path+'.csv') as f:
        return list(csv.DictReader(f))


def draw():
    source=read('kepler')+read('eccentric')+read('lift')
    plots=[(f'e = {e}',[r for r in source if r['series']=='wall' and r['e']==e
           and r['done']==r['nominal'] and float(r['max_rel_H'])<1
           and abs(float(r['ms'])/float(r['budget'])-1)<=.15]) for e in ['0.50','0.90','0.99']]
    out=['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1170 536" role="img">',
         '<title>Kepler energy error versus accumulated apsidal precession</title>',
         '<desc>Both axes are log base ten. Small errors are toward the lower left in each panel.</desc>',
         '<style>text{font-family:system-ui,sans-serif;fill:#233750;font-size:13px}.h{font-size:23px;font-weight:700}.t{font-size:17px;font-weight:650}.grid{stroke:#d9e2e9;stroke-width:1}.lab{font-size:12px;font-weight:650;paint-order:stroke;stroke:white;stroke-width:3px}circle:hover{stroke:#1c3548;stroke-width:3}</style>',
         '<rect width="1170" height="536" rx="12" fill="#f7fafb"/>']
    def label(x,y,s,style='',align='start'):
        out.append(f'<text x="{x}" y="{y}" class="{style}" text-anchor="{align}">{s}</text>')
    label(42,39,'Kepler  ·  10,000 periods','h')
    label(42,64,'Each point is a completed run within 15% of the time target. Both errors improve toward the lower left.')
    out.append('<text transform="translate(20 292) rotate(-90)" text-anchor="middle">Peak sampled relative energy error</text>')
    palette=['#28699e','#db582b','#087c72']
    for i,(title,rows) in enumerate(plots):
        left=77+375*i
        label(left,103,title,'t')
        label(left+300,103,['140 ms','1.5 s','28 s'][i],'','end')
        out.append(f'<rect x="{left}" y="122" width="300" height="300" fill="#fff"/>')
        for k in range(8):
            x=left+300*k/7
            out.append(f'<path class="grid" d="M{x} 122v300"/>')
            label(x,444,f'1e{-4+k}',align='middle')
        for k in range(6):
            y=122+k*60
            out.append(f'<path class="grid" d="M{left} {y}h300"/>')
            label(left-7,y+4,f'1e{-k*2}',align='end')
        # Span 1e-4 to 1e3 radians.
        labels=[]
        for r in sorted(rows,key=lambda a:float(a['max_rel_H'])):
            name=r['method']
            e,p=float(r['max_rel_H']),abs(float(r['apsis']))
            x=left+300*(math.log10(p)+4)/7
            y=122-30*math.log10(e)
            color=palette[2 if name.startswith('BM') else 1 if name.startswith(('FG','Lift')) else 0]
            check=left<=x<=left+300 and 122<=y<=422
            if not check: raise ArithmeticError('figure bounds')
            out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.8" fill="{color}" stroke="white"><title>{name}, {float(r["ms"]):.3f} ms, energy {e:.4g}, precession {p:.4g} rad</title></circle>')
            x0=x+8 if x<left+240 else x-49
            for d in (4,-9,17,-22,30,-35,43):
                y0=y+d
                if all(abs(y0-t)>13 or abs(x0-s)>45 for s,t in labels): break
            offsets={(0,'Chin4'):(-53,-14),(0,'PEFRL'):(-52,4),(0,'FG6'):(8,-12),
                     (1,'FG6'):(-35,-13),(1,'FG4'):(-49,1),(1,'Chin4'):(17,28),
                     (1,'PEFRL'):(39,7),(1,'Y4'):(10,-15),
                     (2,'BM11'):(-48,2),(2,'FG6'):(-36,3),(2,'FG4'):(-38,11),(2,'Y6'):(7,3),
                     (2,'PEFRL'):(10,16),(2,'Chin4'):(-38,-13),(2,'Y4'):(10,4)}
            if (i,name) in offsets:
                dx,d=offsets[i,name]
                x0,y0=x+dx,y+d
            if abs(d)>12: out.append(f'<path d="M{x} {y} L{x0 if x0>x else x0+23} {y0-3}" stroke="{color}" fill="none"/>')
            labels.append((x0,y0))
            label(round(x0,2),round(y0,2),name,'lab')
    label(585,474,'Absolute accumulated Runge–Lenz precession (radians)','t','middle')
    for x,s,c in zip([255,485,800],['Other baselines','Processed force gradients','Blanes–Moan SRKN'],palette):
        out.append(f'<circle cx="{x}" cy="507" r="5" fill="{c}"/>')
        label(x+13,512,s)
    out.append('</svg>')
    Path('kepler-frontier.svg').write_text('\n'.join(out)+'\n')


if __name__=='__main__':
    draw()
