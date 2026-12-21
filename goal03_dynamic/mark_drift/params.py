"""Three-dimensional angular prices with a single measure per displacement order."""
from pricing import *
from math import floor
from collections import defaultdict

def slots(slot,kind):
    k=K[slot]
    raw,fixed=bins(k,kind)
    keys=sorted({(a,b,int(h>0)) for a,b,c,h in [*raw,*fixed]})
    groups=defaultdict(Counter)
    base=F()
    for key in keys:
        a,b,op=key
        for i in range(7):
            for q,mult,tag in cc.combos(slot):
                A=i+a; B=b+sum(q)
                m=A+B
                if not m:continue
                v,r,t=charge(k,kind,key,i,q,tag)
                x=F(m,r)
                h=min(F(B),2*x)
                c=coeffs(k,kind,key,t,i,tag,1-x)*rt(sized[k])*mult*comb(6,i)*up(radius[r],x-h/2)
                if not h:
                    base+=c
                    continue
                q1,q2,q3=q
                # z,t,l in this order. Cost = C*(E[...])^alpha
                params=(h/2,(B-h)/h,A/h,(q2+q3)/h,q1/h,q3/h,q2/h,(h-t)/h)
                groups[r][params]+=c*up(energy[r],h/2)
    return base,{r:list(sorted(d.items())) for r,d in groups.items()}
def proposal(rows):
    import numpy as np
    z,t,l=np.meshgrid(*[np.linspace(0,1,14)]*3,indexing='ij')
    z,t,l=z.ravel(),t.ravel(),l.ravel()
    M=np.stack([z**float(a)*(1-z)**float(b)*t**float(c)*(1-t)**float(d)*l**float(e)*(1-l)**float(f)/(9+t*(9+27*l))**float(g) for (_,a,b,c,d,e,f,g),v in rows])
    y=np.asarray([float(x[0]) for x,_ in rows])
    C=np.asarray([float(c) for _,c in rows])
    p=np.ones(len(z))/len(z)
    for _ in range(100):
        a=M@p
        s=(C*y*np.maximum(a,1e-18)**(y-1))@M
        p=p*s
        p/=p.sum()
    a=np.maximum(M@p,1e-18)
    s=(C*y*a**(y-1))@M
    return dict(theta=[format(x,'.11g') for x in a],cap=format(1.07*s.max(),'.11g'),objective=format(sum(C*a**y),'.11g'))
def run(slot,kind):
    base,groups=slots(slot,kind)
    val={str(r):proposal(x) for r,x in groups.items()}
    return dict(base=out(base),groups=val,expected=out(base+sum(F(o['objective']) for o in val.values())))
if __name__=='__main__':
    print(json.dumps({k:{kind:run(i,kind) for kind in ('R','U')} for i,k in enumerate(K)},indent=2))
