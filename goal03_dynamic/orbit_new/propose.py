"""Generate floating-point proposals. No output is used without box verification."""
from prices import *
from goal03_dynamic.six_static2 import anchors as sa
import anchors as ja
import numpy as np
sa.costs=ja.costs=price
def fit(arr,labels,pad):
    result=min(sa.dual(arr,lam,it=320) for lam in (.02,.07,.17,.29,.42,.58,.73,.9,.975))
    value,lam,theta,_=result
    alpha,C,*_=arr
    baseline=np.sum(C*(1-alpha)*theta**alpha)
    return dict(lam=str(lam),cap=format((value-baseline)*pad,'.13e'),
                theta={k:format(a,'.12e') for k,a in zip(labels,theta)})

def generate():
    out={'static':{}}
    for r,t in groups().items():
        names=[x for x,y in t]
        if all(k[1:]=='000' for k in names):continue
        out['static'][str(r)]=fit(sa.matrix(t,r),names,1.09)
    for j in range(3):
        for L in (6,8):
            name='adc'[j]+str(L)
            out[name]={}
            _,g=c.table(j,L)
            for r,t in g.items():
                if all(not sum(x[1:]) for x,_,_ in t):continue
                keys=[ja.key(x) for x,_,_ in t]
                out[name][str(r)]=fit(ja.shellarr(t,r,j),keys,1.13)
    return out

if __name__=='__main__':
    print(json.dumps(generate(),indent=2))
