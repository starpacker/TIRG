"""Comparison of fixed scalar and displacement columns. Design only."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(root/'weakdual'),str(root/'pupil/audit')]
import m_shift
from m_shift import sf,T
from fractions import Fraction as F
import numpy as np
def run(layers=sf.layers, report=True):
    top=np.load(sf.base/'upper.npz')['top']
    mc=m_shift.curve(top,True)
    tr=T.transport(mc)
    columns=[[],[]]
    for supp in (False,True):
        a=np.load(sf.base/'supplement.npz')['top'] if supp else top
        trial=[layers(mc,supp), layers(None,supp)]
        for q in range(2):columns[q]+=T.points(a,tr,supp,q,trial)
    out=[]
    for q,rows in enumerate(columns):
        area=last=F(0)
        cur=F(1)
        stats={}
        pts=[]
        for v,p,idx in sorted(rows):
            if p>=cur:continue
            if last>0:stats[prev]=stats.get(prev,0)+float((v-last)*cur)
            area+=(v-last)*cur
            last=v;cur=p;prev=idx
            pts.append((area+T.far(p),v,p,idx))
        mi,v,p,idx=min(pts)
        print('best',q,float(mi),float(v),float(p),idx)
        out.append(float(mi))
        if report:
            print('top areas through cutoff')
            for j,a in sorted(stats.items(),key=lambda t:-t[1])[:16]:
                for _,x,y,i in pts:
                    if i==j:print(j, 'price, probability, contribution',*map(float,(x,y,a)))
    return out
if __name__=='__main__':run()
