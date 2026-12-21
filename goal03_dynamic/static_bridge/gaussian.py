"""Rational Gaussian equal-time diagnostic only. The physical law is not Gaussian."""
from bridge import *
from itertools import combinations,combinations_with_replacement
q={k:m+9*dot(k,k) for k in modes}
order=tuple(sorted(modes))
lin=m-1-beta**2/2-sum(1/r for r in q.values())/2
bias=-beta-beta**3/6+sum((9*g*dot(k,k)-beta/2)/r for k,r in q.items())

def total(S):return tuple(map(sum,zip(*S))) if S else zero
def flip(S):return tuple(sorted(map(neg,S)))
def mult(S):return prod(factorial(v) for v in Counter(S).values())
def rate(S):return sum((q[x] for x in S),F())
def cov(S):return prod(1/q[x] for x in S)
def minus(x,y):return tuple(a-b for a,b in zip(x,y))
def remove(S,T):
    a=list(S)
    for x in T:
        if x not in a:return None
        a.remove(x)
    return tuple(a)
def splits(S,n):
    for r in range(min(n,len(S))+1):
        for take in combinations(range(len(S)),r):
            yield tuple(x for j,x in enumerate(S) if j not in take),tuple(S[j] for j in take)
@cache
def fresh(K,n):
    out=[]
    if n==0:return [()] if K==zero else []
    for X in combinations_with_replacement(order,n-1):
        z=minus(K,total(X))
        if z in q and (n==1 or z>=X[-1]):out.append(X+(z,))
    return out

def vertex(k,C,U):
    n=len(C)+len(U)
    if n>3:return F()
    if n==3:w=F(-1,6)
    elif n==2:
        x,y=flip(C)+U
        w=-9*g*dot(x,y)-beta/2
    elif n==1:w=lin
    else:w=bias
    return w*factorial(n)*cov(C)/mult(U)

@cache
def first(S):
    ans=Counter()
    for j,k in enumerate(S):
        for R,C in splits(S[:j]+S[j+1:],3):
            K=total((k,)+C)
            for n in range(4-len(C)):
                for U in fresh(K,n):
                    ans[tuple(sorted(R+U))]+=vertex(k,C,U)
    return ans

def final(S,T):
    # Only the requested target is needed. Match by surviving old legs.
    cost=F()
    assert total(S)==total(T)
    for j,k in enumerate(S):
        R=S[:j]+S[j+1:]
        if len(R)>len(T)+3:continue
        for n in range(min(len(T),len(R))+1):
            if len(R)+len(T)-2*n>3:continue
            for I in combinations(range(len(R)),n):
                U=remove(T,[R[i] for i in I])
                if U is None:continue
                C=tuple(x for i,x in enumerate(R) if i not in I)
                cost+=vertex(k,C,U)
    return cost
def insert(S,M):
    out=Counter({S:F(1)})
    for x in M:
        nxt=Counter()
        for T,v in out.items():
            nxt[tuple(sorted(T+(x,)))]+=v
            n=T.count(neg(x))
            if n:nxt[remove(T,(neg(x),))]+=v*n/q[x]
        out=nxt
    return out

def paths(P):
    E,M,T=[tuple(sorted(k for k,x in zip(legs,P) if x==n)) for n in range(3)]
    A=flip(E)
    U=tuple(sorted(T+M))
    Z=flip(E+M)
    c=mult(A)*cov(A)
    d=mult(Z)*cov(Z)
    assert insert(T,M)=={U:1} and insert(Z,M)[A]*c==d
    assert U!=A and Z!=T
    # Either interval can include all the drift insertions.
    f=first(U)
    assert f[A]==final(U,A)
    if f[A]:yield (rate(U),rate(A)),(rate(T),),f[A]*c
    for X,w in f.items():
        if z:=final(X,A):
            yield (rate(U),rate(X),rate(A)),(rate(T),),w*z*c
    r=first(T)
    assert r[Z]==final(T,Z)
    if r[Z]:yield (rate(A),),(rate(T),rate(Z)),r[Z]*d
    for X,w in r.items():
        if z:=final(X,Z):
            yield (rate(A),),(rate(T),rate(X),rate(Z)),w*z*d
        for Y,v in insert(X,M).items():
            if z:=final(Y,A):
                yield (rate(Y),rate(A)),(rate(T),rate(X)),w*v*z*c

@cache
def residues(R):
    # Inverse Laplace transform of product 1/(t+r).
    rates=Counter(R)
    if len(rates)==1:return [(R[0],len(R)-1,F(1,factorial(len(R)-1)))]
    if len(rates)==len(R):return [(r,0,1/prod(s-r for s in R if s!=r)) for r in R]
    (a,_),(b,_)=rates.most_common()
    assert len(R)==3
    z=1/(b-a)
    return [(a,1,z),(a,0,-z*z),(b,0,z*z)]

@cache
def coeff(R,n):
    # Leading powers independently from the complete homogeneous recursion.
    m=n+1-len(R)
    if m<0:return F()
    p=[F(1)]+[F()]*m
    for r in R:
        for i in range(1,m+1):p[i]-=r*p[i-1]
    z=p[m]/factorial(n)
    assert z==sum(c*(-v)**(n-l)/factorial(n-l) for v,l,c in residues(R) if n>=l)
    return z

@cache
def exp(r):
    z=-h*r
    assert -10<=z<=0
    e=F(1)
    for i in range(72,0,-1):e=1+z*e/i
    D=10**68
    return F(((e+z**73/factorial(73))*D)//1,D),F((e*D)//1+1,D)

def stationarity():
    # Raw shifted-word curvature differs from the pointwise commutator by -L G.
    a,c,d,_=legs
    v0=(q[a]-q[d])*final(legs,())
    def act(i):
        M=remove(legs,(i,))
        return sum(w*z*final(Y,()) for S,w in first((i,)).items() for Y,z in insert(S,M).items())
    return -F(5,6)*v0,-F(5,6)*(act(d)-act(a))

def evaluate(W,pay,contact):
    s=Counter()
    a=Counter()
    for (X,Y),c in pay.items():
        if not c:continue
        for (u,v),w in W.items():
            for x,y in [(u,v),(0,v),(u,0),(0,0)]:
                t=c*w*(-1 if bool(x)!=bool(y) else 1)
                for i in range(6):
                    s[i]+=t*sum(coeff(X,j)*coeff(Y,i-j)*x**j*y**(i-j) for j in range(i+1))
                for p,r,e in residues(X):
                    for q0,l,f in residues(Y):
                        a[p*x+q0*y]+=t*e*f*x**r*y**l*h**(r+l-2)
    assert not any(s[i] for i in (0,1,3,4))
    assert contact==s[2]
    L=H=F()
    for r,c in a.items():
        l,z=exp(r)
        L+=c*(l if c>0 else z)
        H+=c*(z if c>0 else l)
    assert H-L<F('1e-20')
    return dict(nonzero_rates=sum(bool(t) for t in a.values()),leading_h3=end(s[5]*h**3),
                raw_zero=end(contact),finite_minus_zero=[end(L-contact),end(H-contact,True)])
def run():
    C,W,report=groups()
    p={j:Counter() for j in (1,2)}
    count=Counter()
    for g,c in C.items():
        for A,B,z in paths(g):
            j=len(A)+len(B)-2
            count[j]+=1
            p[j][tuple(sorted(A)),tuple(sorted(B))]+=c*z
    both=Counter()
    for t in p.values():both.update(t)
    a,b=stationarity()
    return dict(scope='Gaussian marginal diagnostic, no bound on the physical remainder',
                path_counts=count,order1=evaluate(W,p[1],a),order2=evaluate(W,p[2],b),
                sum=evaluate(W,both,a+b))
if __name__=='__main__':print(json.dumps(run(),indent=1))
