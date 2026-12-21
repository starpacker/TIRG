"""Stationary static pilot using triples and pairs in orthogonal output channels."""
from endpoint2 import *
from math import sqrt
from itertools import combinations
bias=-.824-.824**3/6+sum((.02*(q(k)-m)-.412)/q(k)for k in modes)
lin=m-1-.824**2/2-sum(1/q(k)for k in modes)/2
@cache
def profiles():
    P=[x for x in modes if x!=z.zero]
    A=defaultdict(list)
    for x in P:
        for y in P:
            A[z.total((x,y))].append((z.dot(x,y),1/(q(x)*q(y))))
    B={}
    for k,v in A.items():
        a=sum(w for _,w in v)
        b=sum(x*w for x,w in v)/a
        c=sum((x-b)**2*w for x,w in v)
        B[k]=(sqrt(a),b,sqrt(c))
    C={k:sqrt(sum(B[z.total((k,z.neg(x)))][0]**2/q(x)for x in P if z.total((k,z.neg(x)))in B))for k in modes}
    return B,C
def product_splits(k,P,a,c,d):
    K=z.total((k,)+P)
    n=len(P)+a+c+d
    assert n<=3
    if d==0 and K!=z.zero:return
    if d==1 and (K==z.zero or K not in z.modes):return
    if n==0:alpha,beta=bias,0
    elif n==1:alpha,beta=lin,0
    elif n==2:
        alpha=-.412;beta=0.
        if d==2:beta=-.18
        elif not(a or c):
            H=tuple(z.neg(x)for x in P)+((K,) if d==1 else ())
            alpha-=.18*z.dot(*H)
    else:alpha,beta=-1/6.,0
    if d==0:yield (),alpha
    elif d==1:yield (K,),alpha/sqrt(q(K))
    elif d==2:
        if K not in profiles()[0]:return
        x,y,w=profiles()[0][K]
        yield 0,(alpha+beta*y)*x
        if beta and w:yield 1,beta*w
    else:
        yield 0,alpha*profiles()[1][K]
def falls(n,k):return factorial(n)//factorial(n-k)
@cache
def raw(k,P):
    b=len(P)
    Y=[]
    for a in range(4-b):
        for c in range(4-b-a):
            for d in range(4-b-a-c):
                n=a+b+c+d
                for Q,u in product_splits(k,P,a,c,d):
                    w=factorial(n)/(factorial(a)*factorial(c)*factorial(d)*prod(factorial(t)for t in Counter(P).values()))
                    v=w*u/sqrt(m**(a+c)*prod(q(x)for x in P))
                    Y.append((a,c,d,Q,v))
    return Y
@cache
def sk(H):
    return [(P,tuple(y),s)for n in range(min(len(H),3)+1)for P in sorted(set(combinations(H,n)))for y,s in [remove(H,P)]]
def remove(H,P):
    Y=list(H);s=1.
    for p in P:
        s*=Y.count(p)
        Y.remove(p)
    return Y,s
def packet(R):
    G=defaultdict(Counter)
    for (k,X),u in R.items():
        H=tuple(x for x in X if x!=z.zero)
        G[k,H][len(X)-len(H)]+=u
    return G
def charge(R,base):
    A=Counter()
    for H,v in base.items():
        U=tuple(k for k in H if k!=z.zero)
        rep,d=z.canon(U)
        A[1,rep,0,len(H)-len(U)]+=v*sqrt(nu(H)/d)
    for (k,H),v in packet(R).items():
        nH=sqrt(nu(H))
        for P,V,h0 in sk(H):
            for a,c,d,Q,w in raw(k,P):
                if d<=1:
                    Y=tuple(sorted(V+Q));r,D=z.canon(Y)
                    den=sqrt(h0*(1+V.count(Q[0])if d else 1)/D)
                    b=0
                else:
                    r,D=z.canon(V)
                    den=sqrt(h0*falls(len(V)+d,d)/D)
                    b=Q
                u=nH*w*den
                for j,f in v.items():
                    if j<a:continue
                    l=j-a+c
                    A[max(1,d),r,b,l]+=u*f*sqrt(factorial(j)/m**j*falls(j,a)*falls(l,c))
    phase=A.pop((1,(),0,0),0.)
    norm=Counter()
    for (d,H,b,l),v in A.items():norm[(len(H)+(d if d>1 else 0),l,d)]+=v*v
    rms=sqrt(sum(sum(sqrt(norm[n,l,d])for d in (1,2,3))**2 for n,l in {(n,l)for n,l,d in norm}))
    return dict(center=phase,rms=rms,partial=[sqrt(sum(v for (n,l,e),v in norm.items()if e==d))for d in (1,2,3)])
def report0(P):
    data,W,S,R=interface(P)
    A=charge(R,{():W[()]})
    assert abs(A['center']-data['once_reduced_full_center'])<1e-8
    D=charge({k:-v for k,v in S.items()},W)
    assert abs(D['center']-data['explicit_full_center'])<1e-8
    data.update(reduced=A,direct=D)
    return data
if __name__=='__main__':
    N=Nodes(10)
    P=Propagate(N).all(inputs(N))
    print(json.dumps(report0(P),indent=1))
