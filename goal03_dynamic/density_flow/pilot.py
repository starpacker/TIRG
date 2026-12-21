"""Fisher transport comparison, diagnostic receiving the full P orbit moments."""
import sys
from pathlib import Path
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'cubic_control'))
import quick as c
from math import factorial,comb,sqrt
from collections import defaultdict
from functools import cache
import json
read=c.read
assert __debug__

def inputs():
    out={}
    for p,r in c.j.A.inputs.items():
        out[int(p)]=(float(c.F(r['s']))**int(p),[float(c.F(t['moment'])) for t in r['steps'].values()])
    high=read('transverse_tilt/extended')
    for p,row in high.items():
        n=int(p)
        r=.00141911
        i=28
        ref=high[str(i)]
        C=float(c.F(ref['HS']))**2+(n-2)*float(c.F(ref['op']))**2
        a=out[n-2][0]
        s=(C*a**(1-n/i)+r*(a**.5))
        # s_n^n <= C*a^(1-n/i) x^((n-2)/i)+r*a^.5 x^.5
        x=10000
        for _ in range(300):x=C*a**(1-n/i)*x**((n-2)/i)+r*(a*x)**.5
        out[n]=(x,[float(c.F(t['moment'])) for t in row['steps'].values()])
    return out
def mass():
    raw,den,_=c.get()
    R,n=c.collect(raw,den)
    agg=defaultdict(float)
    for (z,h),val in R.items():
        M=(sum(h)+1487*z)/500
        a=val/c.T/M**2
        u=defaultdict(float)
        u[0,0]=1
        for t in h:
            for (b,r),v in list(u.items()):u[b+1,r+t]+=v*t/500
        for (b,r),v in u.items():
            for l in range(z+1):
                d=z+len(h)-b-l-1
                if d<0:continue
                w=a*v*comb(z,l)*2.974**l/factorial(l+b)
                agg[l,b,d]+=w*(M-r/500-2.974*l)
    return agg
def run():
    T=inputs()
    # p=2j requires j+1=n
    out={}
    agg=mass()
    for z in range(10):
        for b in range(10-z):
            j=z+b
            a=[agg[z,b,k] for k in range(10-j)]
            if not max(a):continue
            opts=[]
            if not j:
                out[z,b]=(sqrt(sum(a)),0)
                continue
            for p,(s,steps) in T.items():
                if p<2*j or (p==2*j and len(a)>1):continue
                v=1 if p==2*j else (p+2*j)/(p-2*j)
                g=sqrt(sum(c*v**k for k,c in enumerate(a)))
                m=min(x*(u/(u+y))**u*(y/(u+y))**y if u+y else x
                      for i,x in enumerate([s]+steps) if (u:=z*p/(2*j))>=0 and (y:=b*p/(2*j)-i)>=0)
                opts.append((g*m**(j/p),p))
            out[z,b]=min(opts)
    vals={str(k):v for k,v in out.items()}
    return dict(pilot=True,scores={p:r[0]**(1/p) for p,r in T.items()},
                total=sum(x[0] for x in out.values()),rank={j:sum(v[0] for k,v in out.items() if sum(k)==j) for j in range(10)},details=vals)
if __name__=='__main__':print(json.dumps(run(),indent=1))
