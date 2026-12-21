"""Positive and negative spectral costs of the square root taken separately."""
from noise import *
from pathlib import Path
from math import prod

here=Path(__file__).resolve().parent
def load(p):return json.loads((here/p).read_bytes())
def trace():
    bins=defaultdict(F)
    diagonal=defaultdict(F)
    for a in S:
        i=K(a)
        for d in S:
            j=K(d)
            k=K(add(a,d))
            diagonal[a]+=quad(i,j,k)/q(j)
            if k not in ns:continue
            bins[a]+=(ell(i,j,k)+ell(k,j,i))**2/(4*q(j))
    assert max(diagonal.values())<F('.034') and e1<0
    return max(bins.values()),sum(x*x for x in bins.values()),sum(x**4 for x in diagonal.values())

def run():
    um=load('noise.json')['bounds']
    op=load('square.json')['bounds']
    s,t,d=trace()
    den=F('1.539')
    data={}
    for p in range(2,29,2):
        # E tr L^(2k) <= (2k-1)!! v^(k-2) tr V^2 for k>=2.
        gn=lambda k:prod(range(1,2*k,2))*s**(k-2)*t
        # || ||L||_S4 ||_(2p) from Schatten Holder in 123 real dimensions.
        sc=upper(123**(p//2-1)*gn(p),2*p)
        delta=(sc+upper(d,4))**2/(2*den**2)
        H=min(F(um[str(p)]['N']),F(um[str(p)]['M'])/2+delta)
        k=max(2,p//2)
        neg=F('.034')+upper(gn(k),2*k)
        b=(p+3)//4*4
        if p<4 or p==b:m=F(op[str(b)]['M_op'])
        else:m=upper(F(op[str(b-4)]['M_op'])**(b-4)*F(op[str(b)]['M_op'])**b,2*p)
        pos=upper(1+m)-1
        v=upper(pos**p+(neg/den)**p,p)
        data[p]=dict(HS=out(H),op=out(min(v,H,m/den)),
                     negative=out(neg/den),positive=out(pos),remainder_HS=out(delta))
    return dict(variance=out(s),trace_V2=out(t),trace_shift4=out(d),bounds=data)

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
