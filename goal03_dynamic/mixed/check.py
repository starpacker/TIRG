"""First-order mixed moment from the joint generator. Exact rational upper estimates."""
from collections import Counter,defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import product,permutations
from math import factorial,ceil,isqrt,prod,comb
from pathlib import Path
from hashlib import sha256
import gzip,json

here=Path(__file__).resolve().parent
doc=(here.parent/'triangle2/coefficients.json.gz').read_bytes()
table=json.loads(gzip.decompress(doc))
assert table['unit']=='1e-24' and table['columns'][2:5]==['early','middle','late']
assert table['columns'][6]=='trial_contraction'
cols=(2,3,4,6)
ball=[tuple(i) for i in table['modes']]
index={x:i for i,x in enumerate(ball)}
K=[9*sum(t*t for t in x) for x in ball]
assert len(K)==123 and max(K)==81 and K[61]==0
add=[[index.get(tuple(a+b for a,b in zip(x,y)),-1) for y in ball] for x in ball]
neg=[index[tuple(-t for t in x)] for x in ball]
actions=[[index[tuple(s[i]*x[p[i]] for i in range(3))] for x in ball]
         for s in product([-1,1],repeat=3) for p in permutations(range(3))]
base=F('2.974')
mu=F('.824')
q=[base+k for k in K]
D=[1+k-F('.0006')*k*k for k in K]
H=F('14.5')
h=H/50
d=F('1.1')
J=[D[i]-h*((F('1.529')+1/d)*k if k else d) for i,k in enumerate(K)]
assert min(J)>0
ratio=max(r/j for r,j in zip(q,J))
delta=list(map(F,['0','.002515','.005493','.010620','.010218','.005915']))
R2,N2=F('.006391'),F('.012608')
w6=F(json.loads((here.parent/'ten/radii.json').read_bytes(),parse_float=str)['W']['6'])
assert w6<=F('.4762')


def rt(x):
    assert isinstance(x,(int,F)) and x>=0
    return F(isqrt(ceil(x*10**64)-1)+1,10**32) if x else F(0)


def show(x,low=False):
    y=x*10**21
    n=y//1 if low else ceil(y)
    return ('-' if n<0 else '')+str(abs(n)//10**21)+'.'+str(abs(n)%10**21).zfill(21)


def tail():
    v=81/(81+base)
    u=H*H/(2*v)
    y=sum(u**(60-i)*(i+1)*(i+2)/factorial(60-i) for i in range(61))
    return F('.18')*rt(123)*(v/H)*rt(y/sum(u**i/factorial(i) for i in range(300)))


def validate_force():
    raw=(here.parents[1]/'goal03r16/validation.txt').read_text(encoding='utf-8').splitlines()
    def row(tag):
        line,=(s for s in raw if s.startswith(tag+' ') and ' by pairs ' not in s)
        return [F(x) for x in line[len(tag):].split()]
    assert len(row('δ(N²)'))==len(delta)==6
    assert all(x<=y for x,y in zip(row('δ(N²)'),delta))
    assert sum(x*x for x in row('R'))<R2 and sum(x*x for x in row('N'))<N2


s0=sum(1/r for r in q)
e0=F('.02')*sum(k/r for k,r in zip(K,q))-mu*(1+s0/2)-mu**3/6
e1=base-1-(s0+mu**2)/2


@lru_cache(None)
def force(k,T):
    """R1-kernel contracted against the unwhitened Wick monomial of shell list T."""
    n=len(T)
    if not n:
        assert k==0
        return e0
    assert 1<=n<=3
    ks=(k,)+T
    qs=[i+base for i in ks]
    a=sum(y*(e1 if n==1 else F(sum(ks)-2*l,100)-mu/2 if n==2 else -F(1,6))
          for l,y in zip(ks,qs))
    den=sum((1+F('.4')*l)*y for l,y in zip(ks,qs))+sum(qs)**2-sum(y*y for y in qs)
    return factorial(n)*(1+F('.4')*k)*a/(den*prod(qs[1:]))


def r1(k,L):
    return force(K[k],tuple(sorted(K[j] for j in L)))


def times(a,interval):
    x,y=interval
    return min(a*x,a*y),max(a*x,a*y)


def price():
    validate_force()
    # G[m,k]: E squared gradient in shell k from residual Wick order m.
    grad=defaultdict(F)
    center=[F(),F()]
    ann=defaultdict(lambda:[F(),F()])
    for M,o,*raw in table['rows']:
        n=len(M)
        if not n:
            continue
        C=tuple(F(sum(raw[2*j+r] for j in cols),10**24) for r in [0,1])
        assert C[0]<=C[1] and all(sum(ball[i][a] for i in M)==0 for a in range(3))
        L2=max(abs(y) for y in C)**2*prod(factorial(v) for v in Counter(M).values())/(o*prod(q[i] for i in M))
        factor=F(0)
        for j,i in enumerate(M):
            grad[n-1,K[i]]+=L2*q[i]
            L=M[:j]+M[j+1:]
            if n<=4:
                factor+=r1(i,L)/D[i]
            if n<=3:
                for b,k in enumerate(add[neg[i]]):
                    if k>=0 and K[b]:
                        factor+=F(K[b],50)*r1(k,L+[b])/(D[i]*J[k])
            for a,b in enumerate(L):
                k=add[i][b]
                if k<0 or not K[b]:
                    continue
                T=L[:a]+L[a+1:]
                rat=F(K[b],50)/(q[b]*D[i])
                factor+=rat*r1(k,T)/J[k]
                key=(k,*T)
                for u in range(2):
                    ann[key][u]+=rat*C[u]
        z=times(factor,C)
        for i in range(2):
            center[i]+=z[i]/2

    # Keep the output as a marked momentum. Aggregate signs before squaring.
    orbit=defaultdict(lambda:[F(),F()])
    for (k,*T),v in ann.items():
        codes={(p[k],*sorted(p[i] for i in T)) for p in actions}
        key=(min(codes),len(codes))
        for i in range(2):
            orbit[key][i]+=v[i]
    down=[F() for i in range(6)]
    for ((k,*T),o),v in orbit.items():
        down[len(T)]+=max(abs(x) for x in v)**2*prod(factorial(c) for c in Counter(T).values())/(o*J[k]*prod(q[i] for i in T))

    Dinv=[F() for i in range(5)]
    dual=Dinv.copy()
    weighted=Dinv.copy()
    ordinary=Dinv.copy()
    rise=[F() for i in range(6)]
    coeff=defaultdict(F)
    for i,k in enumerate(K):
        gain=sum(F(K[b]**2,2500)/(q[b]*J[j]) for b,j in enumerate(add[neg[i]]) if j>=0)
        coeff[k]=max(coeff[k],gain)
    for (m,k),z in grad.items():
        i=K.index(k)
        y=z/(D[i]**2)
        Dinv[m]+=z/D[i]
        dual[m]+=q[i]*y
        weighted[m]+=J[i]*y
        ordinary[m]+=y
        rise[m+1]+=(m+1)*coeff[k]*y
    CY=[rt(a)+rt(b) for a,b in zip(rise,down)]
    cross=2*sum(rt(weighted[i]*down[i]) for i in range(4))
    # Scalar normalized Hermite fourth moments through degree four.
    h4=[1,3,15,93,639]
    assert all(sum((factorial(j)*comb(m,j)**2)**2*factorial(2*m-2*j)
                   for j in range(m+1))==h4[m]*factorial(m)**2 for m in range(5))
    Y4=sum(rt(rt(F(v))*x) for v,x in zip(h4,ordinary))
    L=tail()
    A=N2+ratio*R2/4+2*L*w6**2
    B=sum(Dinv)+cross+sum(y*y for y in CY)+2*L*Y4**2
    corr=sum(delta[m]*(rt(dual[m] if m<5 else F())+rt(ratio)*CY[m])/2 for m in range(6))
    error=rt(A*B)+corr
    assert error<F('2.5e-6')
    return dict(scope='trial_QA first-order displacement only, E[grad P(Z) dot W] in joint coupling',
                input_sha256=sha256(doc).hexdigest(), rows=len(table['rows']),
                H=str(H),d=str(d),quadratic_tail=show(L),max_q_over_J=show(ratio),
                Y_L4_upper=show(Y4),CY_creation_by_order=list(map(show,map(rt,rise))),
                CY_contraction_by_order=list(map(show,map(rt,down))),
                direct_energy=show(sum(Dinv)),mixed_gaussian_upper=show(cross),
                intercept=show(A),quadratic=show(B),radius_core=show(rt(A*B)),
                delta_N2_correction=show(corr),radius_upper=show(error),
                R1_center=[show(center[0],True),show(center[1])],
                first_order_interval=[show(center[0]-error,True),show(center[1]+error)],
                conditions='W6 joint event from ten/PROOF.md. No new sampling, no higher orders included.')


if __name__=='__main__':
    assert __debug__
    print(json.dumps(price(),indent=2))
