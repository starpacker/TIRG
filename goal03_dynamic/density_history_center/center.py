"""Visibility-null controls for both the current drift and the projected filter."""
import sys,json
from fractions import Fraction as F
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_history_filter'))
import moments as M
import rate

def axes(c):
    assert c in 'AB'
    return [(1,0,0),(1,1,0),(1,2,0) if c=='A' else (2,1,0)]

def layer(t,sign,O,mode='all',a=F()):
    D=M.fibers(t,sign)
    if mode=='all':
        for I,v in D.items():
            D[I]=[(H,x) for H,x in v if not set(H+I)<=O]
    elif mode=='noJ':
        # Subtract U's visible-visible term from D, add it back to D-2U.
        for I,v in D.items():
            for j,(H,x) in enumerate(v):
                if not(len(H+I)==2 and set(H+I)<=O):continue
                p,q=(M.K[i]for i in sorted(H+I))
                b=M.m.g(t,p,q)*(1 if p==q else 2)
                y=M.ur(b*b/(M.m.q[p]*M.m.q[q]),M.fr)*M.fr
                assert y.denominator==1
                v[j]=(H,int(y)*(1 if b>=0 else -1))
    else:assert mode=='orig'
    if a:
        p=M.idx[t]
        assert mode=='all'
        b=a
        y=M.ur(b*b/M.m.q[t],M.fr)*M.fr
        assert y.denominator==1
        for I,h in [((),(p,)),((p,),())]:
            D[I]=[(H,x) for H,x in D[I] if H!=h]+[(h,int(y)*(1 if b>=0 else -1))]
    return D

def layers(c,s,mode,a):
    ks=axes(c)
    O={M.idx[t] for t in ks}
    O|={122-i for i in O}
    return [M.split(layer(t,s,O,mode,a))for t in ks]

def cert(c,s,mode='all',a=F()):
    B={};v={};lo=0
    L=layers(c,s,mode,a)
    for d in reversed(range(7)):
        g=sum((z.get(d,[]) for z in L),[])
        H,V,W=M.arrays(g,d)
        B[d],v[d],w=M.masses(d,H,V,W)
        del H,V,W
        lo+=w
    hi=sum(v.values())
    v8=M.walk(B)
    price=2*M.ur(hi+F(rate.tail['sigma'])*M.ur(v8-lo**2))
    return dict(half_squared_fourth_lower=M.out(lo),half_squared_fourth_upper=M.out(hi),
                half_squared_eighth=M.out(v8),norm4_squared=M.out(price),ranks={str(i):M.out(x)for i,x in v.items()})

def budget(c,ap,am):
    vis=rate.load('../density_visible_flow/prices.json')[c]
    return rate.run(F(ap['norm4_squared']),F(am['norm4_squared']),vis=vis)

def ordinary(c,mode='all'):
    old=rate.load('joint.json')[c]
    plus,minus=(cert(c,s,mode)for s in (1,-1))
    if mode=='orig': assert [plus,minus]==[old['plus'],old['minus']]
    return dict(orig=budget(c,old['plus'],old['minus']),plus=plus,minus=minus,**budget(c,plus,minus))

def main():
    M.m.verify_projection()
    data={}
    for c,mode in [('A','all'),('B','all'),('B','noJ')]:
        d=ordinary(c,mode)
        print(c,mode,d['JS_times_four_rate'],d['orig']['JS_times_four_rate'],d['KL'],d['norm4sq'],flush=True)
        data[c+'_'+mode]=d
    dest=base/'center.json'
    if '--write' in sys.argv:
        with dest.open('x',encoding='ascii') as f:json.dump(data,f,indent=2);f.write('\n')
    else:assert data==json.loads(dest.read_bytes())
if __name__=='__main__':main()
