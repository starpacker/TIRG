"""Independent Wick columns and a Gaussian process check of the time assembly."""
from upper import *
import sensor
from itertools import combinations_with_replacement
sys.path.insert(0,str(here.parent/'cubic_control'))
import quick as z
@cache
def canonical(J):
    return z.canon(bytes(t for i,n in enumerate(J)for j in range(n)
                         for k in [z.id0[axes[i]]]for t in (k,122-k)))
def verify_table():
    from math import comb
    table=load('density_tri_variance/extended')
    keys=list(map(tuple,table['powers']))
    assert set(keys)=={p for p in product(range(3),repeat=3)if 0<sum(p)<=4}
    # Use exact compressed vertices from the earlier low-rank work.
    vertices={}
    for J in keys:
        H=canonical(J)
        v=z.column(H)
        l=z.rate(H)*(z.B//500)
        v[H]+=l
        vertices[J]={i:F(x,l)for i,x in v.items()if x}
    def pairing(I):
        C=Counter()
        for J in product(*(range(i+1)for i in I)):
            w=prod(F(fac(i)**2,fac(j)**2*fac(i-j))/v**(i-j)for i,j,v in zip(I,J,q))
            if sum(J)==0:C[b'']+=w
            else:
                for r,x in vertices[J].items():C[r]+=w*x
        return C
    P=[pairing(I)for I in keys]
    assert [str(d[b''])for d in P]==table['means']
    # Accumulate by output word, in orbit normalization.
    weights={}
    for C in P:
        for h in C:
            if not h or h in weights:continue
            weights[h]=F(z.mul(h)*500**len(h),z.orbit(h)*prod(z.q[i]for i in h))
    for i,d in enumerate(P):
        for j in range(len(P)):
            x=sum(weights[h]*a*P[j][h]for h,a in d.items()if h and h in P[j])
            assert x==F(table['gram'][i][j])
    return len(weights)
def base():
    words=Counter()
    for m in range(4):
        for i in legs:
            times=tuple(m+int(j==i)for j in legs)
            words[times]+=W[i]
            words[tuple(m+int(j!=i)for j in legs)]-=W[i]
    assert len(words)==24 and all(words[tuple(4-j for j in l)]==-a for l,a in words.items())
    def cov(A,B,n):
        return prod(rho[i]**abs(x-y)/q[i]+(n and x==y)*sensor.s[i]for i,(x,y)in enumerate(zip(A,B)))
    def variance(n):
        return sum(a*b*cov(A,B,n)for A,a in words.items()for B,b in words.items())/32
    clean=variance(False)
    noise=variance(True)-clean
    # Independent sensor-slot classification.
    g=F()
    for S,items in sensor.words().items():
        y=prod(sensor.s[i]for i,t in S)
        for A,a in items:
            for B,b in items:
                g+=a*b*y*prod(rho[i]**abs(t-dict(B)[i])/q[i]for i,t in A)/32
    assert g==noise
    # Integrate the clean Gaussian backward-gradient covariance by the
    # joint law of x_j and X_j(t), with X_j(t) stationary OU.
    v0=previous(0)**2/prod(q)/2
    for e,i in product(range(4),legs):
        j,k=(i+1)%3,(i+2)%3
        # Damping over h-t on i and slots in S, product of fields at t
        # in S and of the edge starting values elsewhere.
        factors={():W[i],(k,):-W[j],(j,):-W[k],(j,k):previous(e+1)}
        for A,a in factors.items():
            for B,b in factors.items():
                same=set(A)&set(B)
                diff=set(A)^set(B)
                s=2*(q[i]+sum(q[l]for l in same))
                intval=prod(rho[l]for l in diff)*(1-exp(s*h)[0])/s
                v0+=a*b*intval/(q[j]*q[k])
    assert abs(v0/16-clean)<F('1e-20')
    return dict(gaussian_clean=out(clean),gaussian_sensor=out(noise),gaussian_total=out(clean+noise))
if __name__=='__main__':
    res=dict(**base(),gram_rows=verify_table())
    print(res)
    path=here/'verify.json'
    if '--store'in sys.argv:
        with path.open('x')as t:json.dump(res,t,indent=1);t.write('\n')
    else:assert json.loads(path.read_bytes())==res
