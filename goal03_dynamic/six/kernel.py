"""All six centered zero legs. Exact exponential sums including reverse transport.
Times in frame units. (t,b,k) means u^k exp((t+b*u)/D) for 0<=u<=1.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from functools import cache
from math import factorial,comb,lcm
from pathlib import Path
import json,sys

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_sigma.propagation import weights
D=250000
h=F(1,250)
rates=(11974,47974,20974,20974)
om=5948
N=20
S=10**38
assert __debug__


def cut(t,j,w):
    L=[(u-j) for u in t if u>j]
    n=len(L)
    assert n
    q=sum(b for b,u in zip(rates,t) if u>j)
    c=sum(b*(u-j) for b,u in zip(rates,t) if u>j)
    scale=-h*w*F(3*n+4,6)*F(D,om)**2
    p=Counter()
    for i,l in enumerate(L):
        for r,m in enumerate(L):
            f=scale*(F(1,8)+F(i==r,12))
            p[-c,q,0]+=f
            p[-c-om*l,q+om,0]-=f
            p[-c-om*m,q+om,0]-=f
            p[-c-om*(l+m),q+2*om,0]+=f
    return p


def merge(target,p,scale=1,dt=0,db=0):
    for (t,b,k),v in p.items():
        target[t+dt,b+db,k]+=v*scale


def drift(data):
    # z=x-y=p+v is the lag. Integral along the remaining u coordinate.
    middle=defaultdict(Counter)
    ends=defaultdict(Counter)
    stat=Counter()
    separated=defaultdict(Counter)
    for (j,T),H in data.items():
        a=sum(q*(j-r) for q,r in zip(rates,T) if r>=0)
        s=sum(q for q,r in zip(rates,T) if r>=0)
        merge(stat,H,1,-a,-s)
        for l in range(j+1):
            # T=-1 is an observation at x, not an early time.
            yslots=[i for i,r in enumerate(T) if 0<=r<=l]
            b0=sum(rates[i]*(l-T[i]) for i in yslots)
            R=sum(rates[i] for i in yslots)
            k=j-l
            for i in yslots:
                kind=min(i,2)
                rem=tuple(sorted((min(e,2),(-1 if r<0 else max(0,r-l)))
                                 for e,r in enumerate(T) if e!=i))
                assert R==rates[kind]+sum(rates[e] for e,r in rem if r==0)
                # First compare separate cells. Integrate the common positive y factor.
                fee=F(h*D,R)
                P=Counter()
                merge(P,H,fee,-b0)
                merge(P,H,-fee,-b0-(R if k else 0),0 if k else -R)
                merge(separated[kind,rem,j,l],P)
                if any(r>0 for e,r in rem):
                    assert k>0
                    merge(middle[kind,rem,k],P)
                    continue
                # Integrate x at fixed z. Keep h from the single Duhamel insertion.
                for p in ([k-1,k] if k else [0]):
                    E=ends[kind,rem,p]
                    for (t,b,o),v in H.items():
                        assert not o
                        base=t-b0+R*(p-k)
                        f=v*h
                        # Integrand f exp[(base+R*vlag+(b-R)*u)/D].
                        if b==R:
                            if p==k:
                                E[base,R,0]+=f
                                E[base,R,1]-=f
                            else:
                                E[base,R,1]+=f
                        else:
                            m=f*F(D,b-R)
                            if p==k:  # integrate u from vlag to 1
                                E[base+b-R,R,0]+=m
                                E[base,b,0]-=m
                            else:     # integrate u from 0 to vlag
                                E[base,b,0]+=m
                                E[base,R,0]-=m
    return stat,separated,middle,ends


@cache
def exp0(t):
    assert abs(t)<=3*D
    z=F(t,D)
    a=F(1)
    for j in range(56,0,-1):
        a=1+z*a/j
    assert 27*F(3**57,factorial(57))<F(1,S)
    return a*S//1


@cache
def mon(b,k):
    assert abs(b)*2<=D and k in (0,1)
    val=[0]*k+[F(1)]
    for i in range(1,N-k+1):
        val.append(val[-1]*F(b,i*D))
    # exp(t/D) <= 27, exp(abs(b)/D) < 2.
    tail=54*abs(val[-1])*F(abs(b),D*(N-k+1))
    return val,tail


M=lcm(*(comb(N,i) for i in range(N+1)))
C=[[comb(j,i)*(M//comb(N,i)) for i in range(j+1)] for j in range(N+1)]


def powers(P):
    a=[0]*(N+1)
    e=F(0)
    for (t,b,k),v in P.items():
        if not v:continue
        val,tail=mon(b,k)
        f=exp0(t)*v
        for i,g in enumerate(val):a[i]+=(f*g)//1
        e+=abs(v)*(tail+F(4,S))+F(N+1,S)
    return a,e


def variation(B,depth=0):
    if min(B)>=0 or max(B)<=0 or depth==34:
        return abs(sum(B)),sum(map(abs,B))
    left=[]
    right=[]
    for j in range(N+1):
        left.append(B[0]<<(N-j))
        right.append(B[-1]<<(N-j))
        B=[x+y for x,y in zip(B,B[1:])]
    A=variation(left,depth+1)
    C0=variation(right[::-1],depth+1)
    return tuple(F(x+y,2**(N+1)) for x,y in zip(A,C0))


def enclose(P):
    a,e=powers(P)
    B=[sum(u*v for u,v in zip(a,row)) for row in C]
    den=S*M*(N+1)
    m=F(sum(B),den)
    l,r=variation(B)
    out=m-e,m+e,max(0,F(l,den)-e),F(r,den)+e
    assert out[3]-out[2]<F('1e-18')
    return out


def totals(v):
    return tuple(map(sum,zip(*v))) if v else (F(0),)*4


def fmt(x,up=False):
    v=x*10**23
    k=-((-v)//1) if up else v//1
    s=str(abs(k)).zfill(24)
    return ('-' if k<0 else '')+s[:-23]+'.'+s[-23:]


def write(w):
    return dict(signed=[fmt(w[0]),fmt(w[1],True)],
                variation=[fmt(w[2]),fmt(w[3],True)])


def intersect(a,b):
    assert max(a[0],b[0])<=min(a[1],b[1]),(a,b)


def run():
    data=defaultdict(Counter)
    raw=defaultdict(list)
    for t,w in weights().items():
        for j in range(max(t)):
            P=cut(t,j,w)
            merge(data[j,tuple(-1 if r>j else r for r in t)],P)
            raw[j].append(enclose(P))
    # Independent sequential split calculation in time measured from the right.
    review=here.parent/'six_review'
    other=json.loads((review/'cuts.json').read_bytes())['groups']
    alt=json.loads((review/'absolute.json').read_bytes())['groups']
    assert len(data)==len(other)==len(alt)==60
    grouped=defaultdict(list)
    for ref,check in zip(other,alt):
        key=ref['cell'],tuple(ref['history'])
        assert key==(check['cell'],tuple(check['history']))
        P=data[key]
        assert {k:v for k,v in P.items() if v}=={(-a-b,b,0):F(c) for a,b,c in ref['exponents']}
        w=enclose(P)
        intersect(w,tuple(map(F,ref['signed_integral'])))
        intersect(w[2:],tuple(map(F,check['absolute'])))
        grouped[key[0]].append(w)
    cells=[]
    for j in range(4):
        A,B=totals(raw[j]),totals(grouped[j])
        intersect(A,B)
        cells.append(dict(j=j,n=len(raw[j]),merged=len(grouped[j]),raw=write(A),grouped=write(B)))
    stat,sep,mid,lag=drift(data)
    blocks={}
    cert=[]
    for label,p in [('separate',sep),('intermediate',mid),('endpoints',lag)]:
        blocks[label]=defaultdict(list)
        for key,P in sorted(p.items()):
            w=enclose(P)
            blocks[label][key[0]].append(w)
            if label!='separate':
                cert.append(dict(kind=label,slot='acd'[key[0]],rem=key[1],cell=key[2],**write(w)))
    rev={}
    joined=[]
    for i,s in enumerate('acd'):
        plain=totals(blocks['separate'][i])
        c=blocks['intermediate'][i]+blocks['endpoints'][i]
        b=totals(c)
        intersect(plain,b)
        assert b[3]<=plain[3]+F('1e-16')
        rev[s]=dict(before=write(plain),after=write(b),count=[len(blocks['separate'][i]),len(c)])
        joined+=c
    ss=enclose(stat)
    return dict(new_samples=0,reopen=False,gate_D=False,degree=N,cells=cells,
                raw=write(totals(sum(raw.values(),[]))),
                grouped=write(totals(sum(grouped.values(),[]))),
                stationary_coefficient=[fmt(ss[0]),fmt(ss[1],True)],
                derivative=rev,derivative_total=write(totals(joined)),details=cert)


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
