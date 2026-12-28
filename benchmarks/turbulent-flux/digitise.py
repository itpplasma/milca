# Figures 21 and 22 of arXiv:2404.09929 -> CSV, from the vector graphics
# usage: python digitise.py 2404.09929.pdf > stella.csv
import sys
import pymupdf
p = pymupdf.open(sys.argv[1])[16]
words=[(((w[0]+w[2])/2),((w[1]+w[3])/2),w[4],w[2]) for w in p.get_text('words')]
col={(0,0,0):'kinetic,3,0',(.5,.5,.5):'kinetic,3,3',(1,0,0):'kinetic,0,0',(0,0,.5):'adiabatic,3,0'}
panels=[]
for q,xs,names in (('Qi',(93.5,201.7),(('CBC','AUG'),('TJ-II','LHD'),('NCSX','W7-X'))),('Qe',(343.7,451.9),(('CBC','AUG'),('TJ-II','LHD'),('NCSX','W7-X')))):
    y0=(454.8,544.0,633.1) if q=='Qi' else (462.9,552.0,641.2)
    for r in range(3):
        for c in range(2): panels.append((q,names[r][c],xs[c],y0[r]))
def scale(x0,y0):
    t=[(y,float(s)) for x,y,s,x1 in words if s.isdigit() and x1<x0-1 and x1>x0-9 and y0-80<y<y0+6]
    lo=min(t,key=lambda a:a[1]); hi=max(t,key=lambda a:a[1]); return hi[1]/(lo[0]-hi[0])
S={(q,n):scale(x,y) for q,n,x,y in panels}
out=set()
for g in p.get_drawings():
    c=g.get('color'); r=g['rect']
    if not c or len(g['items'])!=8 or g['items'][0][0]!='c' or not 1.5<r.width<2.6: continue
    c=tuple(round(2*x)/2 for x in c)
    if c not in col: continue
    x,y=(r.x0+r.x1)/2,(r.y0+r.y1)/2
    for q,n,x0,y0 in panels:
        if x0-2<x<x0+87 and y0-82<y<y0+2: out.add((n,q,col[c],round((x-x0)/21.1125,2)+0.0,round(max((y0-y)*S[q,n],0),2)))
rows=sorted(out); sys.stdout.write('device,flux,electrons,tprim_i,tprim_e,fprim,value\n'+''.join(f'{a},{b},{c},{d},{e}\n' for a,b,c,d,e in rows))
