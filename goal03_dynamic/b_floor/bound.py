"""Original B camera. Same Stein coupling for both modes, independent of the older shell optima."""
from pathlib import Path
from itertools import product
from functools import cache
from fractions import Fraction as F
from math import comb,ceil
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.edge2 import check as e
from goal03_dynamic.edge_review import check as old
sys.path.insert(0,str(here.parent/'stein_perp'))
from coupled import logs,quartic
assert __debug__
def read(f):return json.loads((here.parent/(f+'.json')).read_bytes())
rt,out,trim=e.rt,e.out,e.trim
I,K,n,h,A,lam,P=e.I,e.K,e.n,e.h,e.A,e.lam,e.P
nonzero=read('stein_perp/checked')['bounds']
wgt=read('stein_perp/weighted')
legs=read('stein_leg/checked')
ext=read('grad_y_ext/extend')
blk=read('stein_diss/block')
orders=range(2,25,2)
B={2:F(blk['2']['0']['upper'])}
W={2:B[2]/9}
for p in orders[1:]:
    s,j=str(p),str(p//2)
    if p<=14:
        W[p]=F(nonzero[s]['steps'][j]['value'])
        B[p]=F(wgt[s][str(p//2-1)]['bound'])
    else:
        W[p]=F(ext[s]['steps'][j]['moment']['value'])
        B[p]=F(ext[s]['steps'][j]['gradient']['bound'])
    B[p]=min(B[p],F(legs['TV2'][s]))
    W[p]=min(W[p],B[p]/9)
@cache
def single(i,p):
    vals=[W[p]/(n[i]*2**(p//2-1)),B[p]/(K[i]*n[i]*2**(p//2-1))]
    if 4<=p<=14:vals.append(F(legs['leg'][str(K[i])][str(p)]['upper'])**p)
    return min(vals)
@cache
def moment(i,g):
    a,b=divmod(g.numerator,g.denominator)
    if not b:return e.ray(i,a)
    return trim(rt(e.ray(i,a)**(g.denominator-b)*e.ray(i,a+1)**b,g.denominator))
@cache
def disp(j,l,u,v,R):
    d=u+v
    assert R>=d>0
    if u==0:return trim(rt(single(l,R)**v,R))
    if v==0:return trim(rt(single(j,R)**u,R))
    frac=F(u,d)**u*F(v,d)**v
    alpha=F(u*R,d)
    beta=F(v*R,d)
    # Conditional uniform orbit. Pay a square in one designated direction.
    weight=min(F(2,n[i]) for i,a in ((j,alpha),(l,beta)) if a>=2) if max(alpha,beta)>=2 else F(1)
    if alpha>=2 and beta>=2:weight=min(weight,F(1,12))
    ang=trim(rt(frac*F(1,2)**d))
    w=trim(rt((weight*W[R])**d,R))*ang
    # Angular allocation with one gradient factor by power concavity.
    score=F(u,d)**u*F(v,d)**v
    cost=F(1,K[j])**u*F(1,K[l])**v
    gr=trim(rt((weight*B[R])**d*cost,R))*ang
    ind=trim(rt(single(j,R)**u*single(l,R)**v,R))
    return min(ind,w,gr)
@cache
def component(j,l,a,b,u,v):
    d=u+v
    if d==0:return e.ray(j,a)*e.ray(l,b)
    vals=[]
    for R in orders:
        if R<d or R==d and a+b:continue
        g=F(1)
        if a+b:
            a1=moment(j,F(a*R,R-d))
            b1=moment(l,F(b*R,R-d))
            g=trim(rt((a1*b1)**(R-d),R))
        vals.append(g*disp(j,l,u,v,R))
    return min(vals)
@cache
def raw(j,l,a,b):
    return sum(comb(a,u)*comb(b,v)*component(j,l,a-u,b-v,u,v)
               for u in range(a+1) for v in range(b+1))
@cache
def mode(i,p):
    vals=[rt(raw(i,(i+1)%3,p,0),p)]
    if p==2:vals.append(rt(P[i]))
    if p==3:vals.append(rt(P[i]*mode(i,4)**4,6))
    return min(vals)
@cache
def pair(i,p):
    j,l=(a for a in I if a!=i)
    k=p//2
    assert p==2*k
    return rt(raw(j,l,k,k),k)

# Exponential transfer under the density ||v||^(p-2).
S={i:9*sum(a*a for a in i) for i in product(range(-3,4),repeat=3) if sum(a*a for a in i)<=9}
curl={i:F('.0016')*sum((q-S[t])**2 for j,q in S.items() if (t:=tuple(a+b for a,b in zip(i,j))) in S) for i in S}
assert len(S)==123 and curl[(0,0,0)]==0
@cache
def logmgf(t):
    vals=[1-2*t*curl[k]/(S[k]+F('2.974')) for k in S]
    assert min(vals)>0
    from math import prod
    return logs(1/prod(vals))/2
def priced(p,H,L):
    g=min(H/t*max(F(p,2),logmgf(t)+logs(L**(p//2-1)/H**(p//2))) for t in (F(j,1000) for j in range(5,96,5)))
    w=max(curl.values())*min(rt(W[r]**2*H**(r-p)*L**(p-2),r) for r in orders if r>=p)
    return trim(F(p,8)*(rt(g)+rt(w))**2)
@cache
def flow(p):
    H=F('1.171432') if p==4 else flow(4)['H']
    assert F(read('channel/rescale')['full']['upper'])<=F('1.171432')
    j=460 if p==4 else 510
    a=1-F('.03058')*rt(j)
    c=a-F('.0004')*j
    prob=e.tail(p,j)
    assert 0<c<1
    L=F(3912) if p==4 else F(28863258)
    if p==4:oldH=F('1.171432')
    else:oldH=F(3912)
    row=e.flow_check(p,j-5,oldH,e.cn[p],F(1871 if p==4 else 10227069))
    assert F(row['radial'])<L
    for _ in range(10):
        cost=priced(p,H,L)
        radial=trim((cost+F('.008')*prob)/(1-F('.0004')*j/a))
        assert radial<=L
        L=radial
    return dict(H=L,j=F(j),cn=c,nonzero=trim(cost+F('.008')*prob/(1-c)),curl_cost=cost)

def score():
    # True score directional p=4 via unweighted Hessian identity.
    zg=sum(curl[i]/(k+F('2.974')) for i,k in S.items())
    hess=(rt(zg)+rt(W[2]*max(curl.values())))**2/4+F('.008')*e.tail(2,460)
    var=[1/(k+F('2.974')) for k in S.values()]
    b=F('.824')
    Z4=(b*b+sum(var))**2+2*sum(x*x for x in var)+4*b*b/F('2.974')
    X2=(rt(Z4,4)+F(blk['4']['root']['upper']))**2
    x=[]
    for i in I:
        k=K[i]
        two=F()
        if 4*k<=81:
            two=F('.04')*4*k*(rt(1/(4*k+F('2.974')))+rt(W[2]/2))
        x.append(rt((4*(1+k)+3*X2+two+rt(20*hess/n[i]))/2))
    return hess,x

def mixed(p):
    j=p//2
    ss=[(mode((i+1)%3,p)*mode((i+2)%3,p)) for i in I]
    if j==3:scale=[e.c(i,6) for i in I]
    if j==4:scale=[e.c(i,4) for i in I]
    if j==5:scale=[rt(e.c(i,2)*e.c(i,4)**4,5) for i in I]
    return rt(sum(rt((2*h*lam[i]*ss[i]*scale[i])**(2*j),j+2) for i in I)**(j+2),2*j)

def ou():
    # Two directional mild formulas in the crossed term, with Brownian kernels.
    import sympy as sp
    x,y,m,r,u,v,w=[sp.symbols(k+':3') for k in ('x','y','m','r','u','v','w')]
    L=[w[i]-sum(w)/2 for i in I]
    z=[y[i]-x[i] for i in I]
    a=[z[i]-(m[i]-r[i])/2 for i in I]
    mu=[u[i]-1 for i in I]
    q1=q2=0
    for i in I:
        j,l=(t for t in I if t!=i)
        X=x[j]*x[l]
        Y=y[j]*y[l]
        TF=L[j]*x[l]*m[j]+L[l]*x[j]*m[l]
        TR=L[j]*y[l]*r[j]+L[l]*y[j]*r[l]
        q1+=w[i]*(X*y[i]-x[i]*Y)
        q2+=L[i]*a[i]*(X+Y-z[j]*z[l])
        q2+=L[i]*(u[j]+u[l])*(X*m[i]-Y*r[i])/2
        q2+=((z[i]-mu[i]*x[i])*TF+(z[i]+mu[i]*y[i])*TR)/2
    assert sp.expand(q1-q2)==0
    def exp_bounds(x,integrated):
        from math import factorial
        assert 0<x<1
        def e1(j):
            return sum((-x)**t/factorial(t+int(integrated)) for t in range(j+1))
        return e1(15),e1(14)
    weight=[(k+F('2.974'))*h for k in K]
    rho=[exp_bounds(x,False)[1] for x in weight]
    av=[exp_bounds(x,True) for x in weight]
    sq=[exp_bounds(2*x,True)[1] for x in weight]
    val=term=U=F()
    drift=read('force_review/high2')
    choices=[]
    for i in I:
        j,l=(t for t in I if t!=i)
        val+=h*(lam[i]*(rho[j]+rho[l])/2*pair(i,4))**2
        # interval upper of E|lambda_j M_j M_{rho,l}+lambda_l M_l M_{rho,j}|^2/(2h)^2
        def quad(ww):
            p=ww[j]-sum(ww)/2
            q=ww[l]-sum(ww)/2
            return sq[l]*p*p+sq[j]*q*q+max(2*p*q*x*y for x in av[j] for y in av[l])
        Q=max(quad(ww) for ww in product(*old.w))
        val+=h*h*P[i]*Q/2
        d=drift[str(K[i])]
        x=rt(F(d['4'][0]),4)*e.t(i,4)
        y=rt(F(d['3'][0]),3)*e.t(i,6)
        term+=h*av[i][1]*min(x,y)
        U+=sq[i]*(h*e.c(i,4)*e.t(i,4))**2
        choices.append([out(x),out(y)])
    return rt(val),term,rt(U),choices

def angular():
    # Pointwise conjugacy and weighted spherical Cauchy in visible coordinates.
    def cost(i,j):
        if j==3:return e.c(i,6)
        return rt(e.c(i,2)**(j-4)*e.c(i,4)**4,j)
    def price(j,both):
        def amplitude(i):
            k,l=(t for t in I if t!=i)
            if both:return mode(k,2*j)*mode(l,2*j)
            return pair(i,2*j)
        return rt(sum((2*h*lam[i]*cost(i,j)*amplitude(i))**2 for i in I))
    U=rt(sum((h*e.t(i,4)*e.c(i,4))**2 for i in I))
    C=rt(sum((h*lam[i]*e.c(i,6)*e.z((i+1)%3,6)*e.z((i+2)%3,6))**2 for i in I))
    vals=[price(j,False) for j in range(3,9)]
    other=[price(j,True) for j in range(3,9)]
    return vals,other,C,U

def orbit_check():
    from itertools import permutations
    legs=((1,0,0),(1,1,0),(-2,-1,0))
    def dr(i,s,p):
        a=tuple(legs[i][p[t]]*s[t] for t in I)
        return min(a,tuple(-x for x in a))
    for i in I:
        j,l=[a for a in I if a!=i]
        D=[(dr(j,s,p),dr(l,s,p)) for s in product((1,-1),repeat=3) for p in permutations(I)]
        assert len(set(D))==12 and all(D.count(x)==4 for x in D)
def main():
    quartic()
    orbit_check()
    e.check_noise()
    old.algebra()
    e.mode=mode
    e.H[2]=F('1.171432')
    for p in (4,6):
        e.H[p]=flow(p)['nonzero']
        e.cn[p]=flow(p)['cn']
    e.c.cache_clear()
    c,z,t=e.c,e.z,e.t
    L=rt(sum(h*(lam[i]*pair(i,4))**2+h*h*A[i]**2*P[i]/8 for i in I))
    C=U=T=0
    for i in I:
        j,l=(t for t in I if t!=i)
        C+=rt((h*lam[i]*z(j,6)*z(l,6)*c(i,6))**6,5)
        U+=rt((h*t(i,4)*c(i,4))**4,3)
        T+=old.brown(6)*t(i,3)/2
    C=rt(C**5,6)
    U=rt(U**3,4)
    R6=rt(sum(rt((2*h*lam[i]*pair(i,6)*c(i,6))**6,5) for i in I)**5,6)
    R8=rt(sum(rt((2*h*lam[i]*pair(i,8)*c(i,4))**4,3) for i in I)**3,4)
    R10=rt(sum(rt((2*h*lam[i]*pair(i,10)*rt(c(i,2)*c(i,4)**4,5))**10,7) for i in I)**7,10)
    R=min(R6,R8,R10)
    noise=e.sensor([pair(i,4) for i in I])
    M=(L+R+C+U+T)**2+sum(noise)
    hess,g=score()
    L1=rt(sum(h*(lam[i]*pair(i,4))**2+h*h*A[i]**2*P[i]/2 for i in I))
    Q1=h*sum(g[i]*e.t(i,4) for i in I)
    Q2=h*sum(e.t(i,4)*rt(g[i]**4+6*g[i]**2*c(i,4)**2+c(i,4)**4,4) for i in I)
    U1=min(U+Q1,Q2)
    mix=[mixed(p) for p in (6,8,10)]
    R1=min(R+C,*mix)
    static=M
    M=(L1+R1+U1)**2+sum(noise)
    assert M<=static
    M0=M
    L2,D2,U2,choices=ou()
    ang,both,C2,_=angular()
    R2=min(*both,min(ang)+C2)
    M=(L2+D2+U2+R2)**2+sum(noise)
    assert M<M0
    return dict(flow={p:{k:out(x,k=='cn') for k,x in flow(p).items()} for p in (4,6)},
       score_M=out(M0),ou_clean=list(map(out,[L2,D2,U2,R2])),D_trials=choices,
       angular=list(map(out,ang)),mixed=list(map(out,both)),C2=out(C2),
       score=list(map(out,g)),hessian=out(hess),new_clean=list(map(out,[L1,R1,U1])),
       trial_mix=list(map(out,mix)),trial_T=list(map(out,[Q1,Q2])),static_M=out(static),
       modes={p:[out(mode(i,p)) for i in I] for p in (2,3,4)},
       pairs={p:[out(pair(i,p)) for i in I] for p in (4,6,8,10)},
       velocity=list(map(out,[R6,R8,R10])),clean=list(map(out,[L,R,C,U,T])),
       sensor=list(map(out,noise)),M2=out(M),KL_lower=out(2*old.mean**2/M,True))
if __name__=='__main__':print(json.dumps(main(),indent=2))
