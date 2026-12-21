"""Physical scalar drift control, using interval quadrature only on the comparison effective law."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,ceil,factorial,isqrt,prod,lcm
import json
assert __debug__
here=Path(__file__).resolve().parent
tab=json.loads((here/'kernel.json').read_bytes())
m=F('2.974')
A=[tuple(map(F,row)) for row in tab['conditional_wick']]
C=[tuple(map(F,row)) for row in tab['cross_wick']]
B=list(map(F,tab['drift_power']))
V=list(map(F,tab['variance_power']))
kappa=-B[1]-B[2]*B[2]/(-3*B[3])
def rt(x):return F(isqrt(x*10**72//1),10**36)
def hi(x):return rt(x)+F(1,10**36)
def fmt(x,up=False,d=28):
    j=ceil(x*10**d) if up else x*10**d//1
    return ('-' if j<0 else '')+str(abs(j)//10**d)+'.'+str(abs(j)%10**d).zfill(d)
def interval(t):return [fmt(t[0]),fmt(t[1],True)]
def mul(x,y):
    v=[a*b for a in x for b in y]
    return min(v),max(v)
def plus(*p):return tuple(map(sum,zip(*p)))
def value(B,x):return sum(a*x**i for i,a in enumerate(B))
def coeffs(N=1100,B=B):
    # exp(sum a_k z^k), y = 5 z. The integrals use z in [-1,1].
    D=10**110
    r=F(3,2)
    kx=[a*5**i for i,a in enumerate(B,1)]
    scale=lcm(*(x.denominator for x in kx))
    ints=[int(x*scale) for x in kx]
    lo=[D];up=[D]
    for n in range(1,N+1):
        a=sum(t*(lo if t>0 else up)[n-j] for j,t in enumerate(ints,1) if j<=n)
        b=sum(t*(up if t>0 else lo)[n-j] for j,t in enumerate(ints,1) if j<=n)
        lo.append(a//(scale*n))
        up.append(-((-b)//(scale*n)))
    R=sum(abs(v)*r**k/k for k,v in enumerate(kx,1))
    err=F(3**ceil(R),1)/r**(N+1)
    assert err<F('1e-35')
    def raw(k):
        def integral(P):
            return sum(F(P[n],n+k+1) for n in range(k%2,N+1,2))/D
        left=integral(lo)-err
        right=integral(up)+err
        return 2*5**(1+k)*left,2*5**(1+k)*right
    def tail(j,k):
        a=-j*value(B,j*5)
        t=-sum(v*(5*j)**i/i for i,v in enumerate(B,1))
        assert a>0 and t>0
        e=sum(t**n/factorial(n) for n in range(120))
        return sum(comb(k,n)*5**(k-n)*factorial(n)/a**(n+1) for n in range(k+1))/e
    out=[]
    for k in range(3):
        a,b=raw(k)
        left=tail(-1,k)
        right=tail(1,k)
        lo1=a-(left if k%2 else F())
        hi1=b+right+(left if k%2==0 else F())
        out.append((F(lo1*D//1,D),F(ceil(hi1*D),D)))
    return out

def mom(k):
    if k%2:return F()
    return F(prod(range(1,k,2)),1)/m**(k//2)
def var(k):return sum(x*mom(k+j) for j,x in enumerate(V))
def lower_projection():
    # Polynomial projection in the weighted scalar space. 1/V never approximated.
    a=[sum(u)/2 for u in C]
    f=[a[0]-a[2]/m,a[1]-3*a[3]/m,a[2],a[3]]
    for N in (4,8,12):
        vec=[sum(x*mom(k+j) for j,x in enumerate(f)) for k in range(N)]
        mat=[[var(i+j) for j in range(N)] for i in range(N)]
        from math import ceil
        def cut(v):return F(ceil(v*10**32),10**32)
        aug=[r+[t] for r,t in zip(mat,vec)]
        for i in range(N):
            assert aug[i][i]>0
            aug[i]=[x/aug[i][i] for x in aug[i]]
            for j in range(N):
                if i!=j:aug[j]=[x-aug[j][i]*y for x,y in zip(aug[j],aug[i])]
        y=[cut(row[-1]) for row in aug]
        norm=hi(sum(y[i]*y[j]*mat[i][j] for i in range(N) for j in range(N)))
        num=sum(x*v for x,v in zip(y,vec))
        err=sum((u[1]-u[0])*hi(F(factorial(j))/m**j/F(tab['variance_min_ge']))/2 for j,u in enumerate(C))
        yield num/norm-err

def run():
    assert kappa>2 and value(B,F('.05'))<0<value(B,F())
    s=coeffs()
    a,b=s[0]
    EY=mul(s[1],(1/b,1/a))
    E2=mul(s[2],(1/b,1/a))
    theta=plus(A[0],mul(A[1],EY),mul(A[2],(E2[0]-1/m,E2[1]-1/m)))
    assert 0<theta[1]-theta[0]<F('1e-22')
    # Synchronous scalar contraction about the unique zero r in (0,.05).
    r=F('.05')
    c0=(A[1][1]+2*A[2][1]*(r+hi(r*r+1/kappa)))/kappa
    c1=A[2][1]/kappa
    norm=c0*hi(var(0))+c1*hi(var(2))
    ortho=max(lower_projection())
    # Direct alternative based only on the actual 4th-moment displacement.
    w=F(json.loads((here.parent/'free_mean/mixed.json').read_bytes())['4']['s'])
    dr=A[1][1]*w+A[2][1]*(2*hi(1/m)*w+w*w)
    return dict(curvature_lower=fmt(kappa),comparison_Y=interval(EY),comparison_Y2=interval(E2),
           theta=interval(theta),bare_mu_A=interval((A[0][0]-dr,A[0][1]+dr)),
           scalar_control_absolute_bound=list(map(lambda x:fmt(x,True),(c0,c1))),
           norm_control_transverse_upper=fmt(norm,True),transverse_projection_lower=fmt(ortho),
           remaining_transverse_lower=fmt(ortho-norm),
           scope='Only the conditioned scalar block is evaluated under the physical law.')
if __name__=='__main__':print(json.dumps(run(),indent=1))
