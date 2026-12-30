"""Exact sharpened conventional critical conditional-force floor from actual score/radial + Lambda certificates."""
from signed import *
from functools import lru_cache
def cert(t,ell,cap=Q('1.55')):
    # For tau >= -.3 actual full x=sqrt(EQ)<9.23, Lambda <= x/6<1.539.
    gu=Q('.526') if t<=Q('.234') else Q('.553')
    data=grid(gu)
    best=F(100);arg=None;rows=0
    l=ell
    while l<cap:
        h=min(l+Q('.0025'),cap)
        zl=6*l; zh=6*(h+t)
        j=b=F(0)
        for _ in range(7):
            if j>zh:break
            m=root(zh-j)
            z=min(max(9*t,zl,j),zh)
            Y=(18*N+18*t*z-z*z-(162-AHI*m)*b)/EPS
            if Y<0:break
            Y=F(ceil(8*Y),8)
            j1,b1=floor_pair(data,h,Y);j,b=max(j,j1),max(b,b1)
        if j<=zh:
            m=root(zh-j);z=min(max(9*t,zl,j),zh)
            Y=(18*N+18*t*z-z*z-(162-AHI*m)*b)/EPS
            if Y>=0:
                # For each lambda interval, lambda² / [(.5)(lambda+sqrt(lambda²+Y/36))]
                # is increasing in lambda>0 and decreasing in Y.
                floor=2*l*l/(l+root(l*l+Y/36))
                if floor<best:best=floor;arg=(l,h,Y,j,b)
        rows+=1;l=h
    return dict(tau_min=-float(t),Lambda_lower=float(ell),floor=float(best),floor_exact=str(best),rows=rows,worst=[str(y) for y in arg],floor_down_1e6=int(best*10**6//1))
if __name__=='__main__':
    import json
    results=[cert(Q(t),Q(l))for t,l in [('.234','.093'),('.20','.12'),('.175','.14'),('.15625','.157'),('.30','.020')]]
    print(json.dumps(results,indent=2))
