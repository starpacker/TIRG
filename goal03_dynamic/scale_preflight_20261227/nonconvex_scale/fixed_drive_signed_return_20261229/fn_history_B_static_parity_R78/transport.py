import numpy as np, sympy as s, json
from itertools import product
from collections import defaultdict
from scipy.integrate import solve_ivp
from pathlib import Path
P=Path(__file__).parent
z0sym=s.symbols('z')
neg=lambda x:tuple(-a for a in x)
add=lambda p,q:tuple(x+y for x,y in zip(p,q))
mulint=lambda n,p:tuple(n*x for x in p)
dot=lambda p,q:9*sum(x*y for x,y in zip(p,q))
can=lambda p:min(p,neg(p))
zero=(0,0,0); a=can((1,0,0)); b=can((1,1,0)); c=can((2,1,0))
def ef(p):
    return {zero:s.S(1)} if p==zero else {p:1/s.sqrt(2),neg(p):1/s.sqrt(2)}
def mul(f,g,gradient=False):
    d=defaultdict(lambda:s.S(0))
    for p,x in f.items():
        for q,y in g.items():d[add(p,q)]+=x*y*(-dot(p,q) if gradient else 1)
    return {p:s.expand(v) for p,v in d.items() if s.expand(v)!=0}
def scale(f,v):return {p:s.expand(x*v) for p,x in f.items()}
def plus(f,g):
    d=dict(f)
    for p,v in g.items():d[p]=s.expand(d.get(p,0)+v)
    return {p:v for p,v in d.items() if v!=0}
def ip(f,g):return s.expand(sum(v*g.get(neg(p),0) for p,v in f.items()))
base=plus(ef(c),scale(ef(mulint(3,c)),z0sym))
base2=mul(base,base);base3=mul(base2,base)
def norm2(p):return sum(x*x for x in p)
def solve(R):
    proj=lambda f:{p:v for p,v in f.items() if norm2(p)<=R*R}
    G=scale(proj(base3),s.Rational(1,6)); B=proj(mul(base,base,True))
    def HM(p):return scale(proj(mul(base2,ef(p))),s.Rational(1,2))
    def DB(p):return scale(proj(mul(base,ef(p),True)),2)
    def D2G(p,q):return proj(mul(base,mul(ef(p),ef(q))))
    def D2B(p,q):return scale(proj(mul(ef(p),ef(q),True)),2)
    def block(p):return sorted({can(add(p,mulint(2*m,c))) for m in range(-10,11) if norm2(add(p,mulint(2*m,c)))<=R*R})
    A=block(a); C=block(b); Z=block(zero)
    def Hsym(V):return s.Matrix([[s.simplify(ip(ef(i),HM(j))) for j in V]for i in V])
    HA=Hsym(A); HC=Hsym(C); HZ=Hsym(Z)
    def integrate_G(i,j,k):return s.simplify(ip(ef(i),D2G(j,k)))
    T=np.empty((len(Z),len(A),len(C)),dtype=object)
    F2=np.empty((len(A),len(C)),dtype=object)
    F1=np.empty((len(Z),),dtype=object)
    for k,p in enumerate(Z):
        F1[k]=s.simplify(ip(DB(p),G)+ip(B,HM(p)))
        for i,q in enumerate(A):
            for j,r in enumerate(C):T[k,i,j]=integrate_G(p,q,r)
    for i,p in enumerate(A):
        for j,q in enumerate(C):
            F2[i,j]=s.simplify(ip(D2B(p,q),G)+ip(DB(p),HM(q))+ip(DB(q),HM(p))+ip(B,D2G(p,q)))
    Ha=s.lambdify(z0sym,HA,'numpy');Hb=s.lambdify(z0sym,HC,'numpy');Hz=s.lambdify(z0sym,HZ,'numpy')
    def make(M):
        shape=M.shape
        f=s.lambdify(z0sym,list(M.flat),'numpy')
        return lambda x:np.asarray(f(x),dtype=float).reshape(shape)
    Tf=make(T);F2f=make(F2);F1f=make(F1)
    z0=float(s.nroots(3*z0sym**3+6*z0sym+1)[0])
    def tangent(M,block,p):
        k=block.index(p); hid=[i for i in range(len(block)) if i!=k]; ans=np.zeros(len(block));ans[k]=1
        if hid:ans[hid]=-np.linalg.solve(M[np.ix_(hid,hid)],M[hid,k])
        return ans
    Ja=tangent(Ha(z0),A,a);Jb=tangent(Hb(z0),C,b)
    y0=-np.linalg.solve(Hz(z0),np.einsum('kij,i,j->k',Tf(z0),Ja,Jb))
    n=len(A);m=len(C);l=len(Z)
    def rhs(t,x):
        z,xx=x[:2]; U=x[2:2+n]; V=x[2+n:2+n+m];Y=x[2+n+m:2+n+m+l]
        alpha=.25+.25*z+.5*z*z
        dz=-(1/12+z/4-z*z/4-z**3/4)
        return np.r_[dz,-alpha*xx,-Ha(z)@U,-Hb(z)@V,-(Hz(z)+alpha*np.eye(l))@Y-np.einsum('kij,i,j->k',Tf(z),U,V),xx*(U@F2f(z)@V+F1f(z)@Y)]
    initial=np.r_[z0,1.,Ja,Jb,y0,0.]
    sols=[]
    for tol in (1e-9,1e-12):
        sol=solve_ivp(rhs,(0,100),initial,rtol=tol,atol=tol*.01,method='DOP853',t_eval=[10,20,40,60,100])
        sols.append(dict(tol=tol,ts=sol.t.tolist(),integral=sol.y[-1].tolist(),remaining_x=sol.y[1].tolist(),success=bool(sol.success)))
    out=dict(scope='source-only deterministic quartic flow nominal integration, not interval certified',R=R,A=A,B=C,Z=Z,JA=Ja.tolist(),JB=Jb.tolist(),Y0=y0.tolist(),z0=z0,sols=sols,HA=str(HA),HB=str(HC),HZ=str(HZ),F1=F1.tolist(),F2=F2.tolist(),T=T.tolist())
    return out
if __name__=='__main__':
    rows=[]
    for R in (7,8):
        r=solve(R); print(R,r['A'],r['B'],r['Z'],r['sols'],flush=True);rows.append(r)
    (P/'NOMINAL_R78.json').write_text(json.dumps(rows,default=str,indent=2)+'\n')
