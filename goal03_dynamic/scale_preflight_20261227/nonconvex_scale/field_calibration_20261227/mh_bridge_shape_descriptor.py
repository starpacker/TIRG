"""Exact polynomial representation of original R3 accepted bridge shape.
Deterministic Fourier/Gram diagnostic, not a sampling certificate.
Frozen endpoints and any held states are anchors. No physical trajectories."""
import numpy as np
from itertools import product
from collections import defaultdict
from math import comb
from mh_local_affine_check import wave,K,idx,N,cells,h,g,field,restrict,model,state,logk
z0=(0,0);zero=(0,0,0,0)
def add(*Ps):
 d=defaultdict(float)
 for P in Ps:
  for k,v in P.items():d[k]+=v
 return dict(d)
def mul(c,p):return {k:c*v for k,v in p.items()}
def embed(P,side):return {(i,j,0,0)if not side else(0,0,i,j):v for (i,j),v in P.items()}
def ev(P,z):return sum(v*np.prod([x**i for x,i in zip(z,key)])for key,v in P.items())
def square(P):
    d=defaultdict(float)
    terms=list(P.items())
    for i,(p,v) in enumerate(terms):
        for j,(q,u) in enumerate(terms[:i+1]):
            k=tuple(a+b for a,b in zip(p,q))
            d[k]+=(1 if j==i else 2)*np.vdot(v,u).real
    return dict(d)
def grad(x):return [field(3j*wave[:,j]*x)for j in range(3)]
def ebasis(k):
    e=[]
    for phase in (1,1j):
        x=np.zeros(123,complex);x[idx[k]]=phase/np.sqrt(2);x[idx[tuple(-np.array(k))]]=np.conj(x[idx[k]]);e.append(x)
    return e
def field_polys(w,k):
    e=ebasis(k);u=[field(x)for x in e];w0=field(w);gw=grad(w);ge=[grad(x)for x in e]
    V,G,F=model(w);Gp={z0:G};Fp={z0:F};Vp={z0:V}
    lin=[(1,0),(0,1)];quad=[(2,0),(1,1),(0,2)]
    for i,m in enumerate(lin):
        Gp[m]=(K+1)*e[i]+restrict(w0*w0*u[i])/2
        Fp[m]=2*g*restrict(sum(x*y for x,y in zip(gw,ge[i])))
        Vp[m]=np.mean(w0**3*u[i])/6
    for (i,j),m in zip([(0,0),(0,1),(1,1)],quad):
        c=1 if i==j else 2
        Gp[m]=c*restrict(w0*u[i]*u[j])/2
        Fp[m]=c*g*restrict(sum(x*y for x,y in zip(ge[i],ge[j])))
        Vp[m]=c*np.mean(w0*w0*u[i]*u[j])/4+(46/2 if i==j else 0)
    for i,m in enumerate([(3,0),(2,1),(1,2),(0,3)]):Gp[m]=e[0 if i%2==0 else 1]/4
    Vp[(4,0)]=Vp[(0,4)]=1/16;Vp[(2,2)]=1/8
    return Gp,Fp,Vp,e
def prop_square(w,v,k,active=True):
    G,F,V,e=field_polys(w,k)
    P={zero:v-w+h*G[z0]-(h*F[z0]if active else 0)}
    for yz in set(G)|set(F):
        if yz==z0:continue
        key=embed({yz:0},0)
        kk=next(iter(key));P[kk]=h*G.get(yz,np.zeros(123))-(h*F.get(yz,np.zeros(123))if active else 0)
    for j,key in enumerate([(1,0),(0,1)]):
        l=(*key,0,0);r=(0,0,*key)
        P[l]=P.get(l,np.zeros(123))-e[j];P[r]=e[j]
    return square(P),V
def reverse(P):return {(c,d,a,b):v for (a,b,c,d),v in P.items()}
def edge(w,v,k):
    p,V=prop_square(w,v,k,True);q,W=prop_square(v,w,k,True);q=reverse(q)
    p0,_=prop_square(w,v,k,False);q0,_=prop_square(v,w,k,False);q0=reverse(q0)
    gate=add(embed(V,0),mul(-1,embed(W,1)),mul(1/(4*h),p0),mul(-1/(4*h),q0))
    sym=mul(-1/(8*h),add(p,q))
    return sym,gate
def shift(P,c):
    out=defaultdict(float)
    for k,v in P.items():
        for j in product(*[range(n+1)for n in k]):
            out[j]+=v*np.prod([comb(n,m)*x**(n-m)for n,m,x in zip(k,j,c)])
    return dict(out)
def rad(P,r,constant):
    return sum(abs(v)*np.prod([x**n for n,x in zip(k,r)])for k,v in P.items() if constant or any(k))
def oscillation(P,Q,center,r):
    # Bound shape oscillation S−S' = Δpoly − .5(|L|−|L'|)
    dp=shift(add(P[0],mul(-1,Q[0])),center)
    l=shift(P[1],center);m=shift(Q[1],center)
    rl=rad(l,r,False);rm=rad(m,r,False);cl=l.get(zero,0);cm=m.get(zero,0)
    s1=1 if cl>rl else (-1 if cl < -rl else 0);s2=1 if cm>rm else(-1 if cm < -rm else 0)
    if s1 and s2: gate=rad(add(mul(s1,l),mul(-s2,m)),r,False)
    else:
        # For uncertain kinks: split scalar margin difference from coefficient remainder.
        dl=add(l,mul(-1,m));gate=min(abs(cl-cm),2*min(rl,rm))+rad(dl,r,False)
        # Osc(abs(L)-abs(L')) <=2min(|margin_diff|, osc(L)) +2 radius(Δ nonconstant).
        # choose either base polynomial; our 2*min radius is osc upper.
    return 2*rad(dp,r,False)+gate, (s1,s2),rl,rm
if __name__=='__main__':
 k=(2,1,0);e=ebasis(k);w=state(.8,.2);v=state(1.1,-.3)
 for z in (w,v):
    z[idx[k]]=z[idx[tuple(-np.array(k))]]=0
 P=edge(w,v,k)
 for z in product((-.12,.04,.17),repeat=4):
    x=w+e[0]*z[0]+e[1]*z[1];y=v+e[0]*z[2]+e[1]*z[3]
    true=(logk(x,y)+logk(y,x))/2
    proxy=ev(P[0],z)-abs(ev(P[1],z))/2
    assert abs(true-proxy)<5e-10,(z,true,proxy)
 print('accepted symmetric edge exact Fourier Gram reconstruction: PASS 81 points, terms',len(P[0]),len(P[1]))
 for amp in (.001,.01,.05):
    wp=w.copy();vp=v.copy();wp[idx[(0,0,0)]]+=amp;vp[idx[(0,0,0)]]+=amp
    Q=edge(wp,vp,k);center=(.07,-.05,.09,.01);r=(.07,)*4
    bound,signs,r1,r2=oscillation(P,Q,center,r)
    samples=[]
    for delta in product(np.linspace(-.07,.07,5),repeat=4):
        z=np.array(center)+delta
        samples.append(ev(P[0],z)-abs(ev(P[1],z))/2-ev(Q[0],z)+abs(ev(Q[1],z))/2)
    actual=max(samples)-min(samples)
    assert actual<=bound+1e-9
    print('hidden uniform-mode change',amp,'shape osc upper',bound,'grid',actual,'sign certainty',signs,'gate radii',r1,r2,'truncated KL upper',bound*bound/8)
