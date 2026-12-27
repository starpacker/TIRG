"""R3 actual gate kink price by conditional Gaussian integration by parts.
Protected inputs only; no new samples. Run with path to TIRG_Phase03_signed.
"""
from pathlib import Path
import sys
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve()
# Reuse audited interval moment routines, not its final report driver.
src=root/'shell_dec/price.py'
s=src.read_text().split('for k in (1,3,5):')[0]
ns={'__file__':str(src)}
exec(compile(s,str(src),'exec'),ns)
R=ns['R'];iv=ns['iv'];sqrt=iv.sqrt;h=ns['h'];Q=ns['Q'];W=ns['W'];n=len(W);force=ns['force']
vec=ns['vec'];graph=ns['graph'];rootp=ns['root'];nl=ns['nonlinear'];pairings=ns['pairings'];gam=ns['gam']
from functools import cache
from fractions import Fraction as F
from scipy.special import ndtri
from math import floor,factorial,comb
sys.path.insert(0,str(root/'src'))
import current as C
iv.dps=50
S=[k for k in W if Q[k]==82];d=len(S);a=2*h;v=a*d
bare=[1/R(Q[k])for k in W]
lowmu=[(1-h*Q[k])**2/Q[k]+a*(k not in S)for k in W]
lowdiff=[h*h*Q[k]+a*(k not in S)for k in W]
fully=[(1-h*Q[k])**2/Q[k]+a for k in W]
tightfully=[gam[i]*(1-h*Q[k])**2+a for i,k in enumerate(W)]
@cache
def fbound(p):
 f=iv.sqrt(ns['c']/(16*h))*(n+4*p)
 return min([f.b]+[rootp((R(k)/100/(16*h))**(p//2)+f**p*sqrt(force[k][0]),p).b for k in [25,30,35,40,50,70,100]])
@cache
def xp(p):return vec(bare,p)
@cache
def ml(p):return vec(lowmu,p)+h*nl(p)
@cache
def dl(p):return vec(lowdiff,p)+h*nl(p)
@cache
def y2(p):return sqrt(ml(p)**2+v)
@cache
def yQ(p):return sqrt((vec([lowmu[i]*Q[k]**2 for i,k in enumerate(W)],p)+82*h*nl(p))**2+v*82**2)
@cache
def y6(p):
 z=min(graph(tightfully,6,p).b,(sqrt(sum(fully))*rootp(R(pairings(p)),p)).b)
 return z+R(n)**(R(1)/3)*h*nl(p)
@cache
def B(p):
 # Even majorant for integral (E[y(y-x)-h*y*G(y)])_+.
 # x dot G(x)>=0 so drop that term before calculating positive part.
 posdot=sqrt(a)*rootp(R(pairings(p))/2,p)*xp(p)
 m=ml(2*p)*dl(2*p)
 dprod=h*xp(2*p)*fbound(2*p)+dl(2*p)**2+posdot
 minus=h/2*y2(2*p)*(yQ(2*p)+y6(6*p)**3/6)
 return (m+dprod)/2+v+minus
PARS=[2,4,6,8,10,12,14,16]
for p in PARS:
 print('Bplus even majorant passive L',p,ns['up'](B(p),12))
# For fixed p event prob bound, actual prefix uses even L2 density (clipped)
# and independent low innovations; TV remainder from original protected prefix.
evmax=max(C.radius(i)[0].b for i in range(48,64))
tv=max(C.pref[i][1].b for i in range(48,64))
print('prefix even L2 radius max',ns['up'](evmax,12),'TV',ns['up'](tv,18))
def bad(th):
 p=min([R(1).b]+[((B(k)/th)**k).b for k in PARS])
 # Cauchy using probability p and bounded payoff; sqrt(p) is monotone.
 return min(R(1).b,(p+evmax*sqrt(p)+tv).b)
# Conditional good subspace m has L2 Hessian eigenvalues <=-b.
# From trace of positive b_+ operator: if integral b_+ <= beta*(d-m+1)/d then
# at most d-m eigenvalues strictly greater than beta (use strict threshold).
# To avoid boundary integer issues use d-m, a slightly stronger condition.
# Source-conditional high-chaos sigma_j L2 price from collaborator orbit receipt:
# total j>=3 <=9.483294e-8, j>=4 <=3.233505e-9, j>=5<=3.403782e-16, j6<=8.63836e-19.
# For outer L2 of vector Gaussian gradient's conditional L4 norm,
# Minkowski over outer state/innovation and chaos degrees.
sig3=sqrt(R('9.483294e-8'));sig4=sqrt(R('3.233505e-9'));sig5=sqrt(R('3.403782e-16'));sig6=sqrt(R('8.638361e-19'))
def chaos4(q):
    # Rank-one Hermite fourth moment bounds arbitrary scalar q-th chaos;
    # vector norm follows componentwise Minkowski.
    k=sum((factorial(r)*comb(q,r)**2)**2*factorial(2*q-2*r)for r in range(q+1))
    return (R(k)/(factorial(q)**2))**R('.25')
grad4=sum(chaos4(j-1)*sqrt(R(j))*sig for j,sig in zip(range(3,7),[sig3,sig4,sig5,sig6]))
print('true aggregate conditional gradient L4 outer L2 upper',ns['up'](grad4,15))
def band(eta,m,beta):
 b=h*h*82**2-h*beta
 assert b>0
 threshold=beta*(d-m)/d
 fail=bad(threshold)
 # Stein Skorokhod divergence L2 bound, and noncentral inverse moments.
 cv=sqrt(1/R(m-2)+R(m)/((m-2)*(m-4)))/(2*b)
 ve=1/(b*R((m-2)*(m-4))**R('.25'))
 A=eta*eta*cv+eta*fail;D=eta*(ve*grad4)**2
 # integrated over all actual sources: T<=A+sqrt(D*T)
 T=((sqrt(D)+sqrt(D+4*A))/2)**2
 return min(T.b,eta.b),fail,cv,ve
for eta0 in ('0.00001','0.00003','0.0001','0.0003','0.001','0.003'):
 eta=R(eta0)
 best=min([(band(eta,m,R(j)/10),m,j)for m in range(6,28)for j in range(10,66)],key=lambda z:ns['up'](z[0][0],18))
 (T,fail,cv,ve),m,j=best
 print('band',eta0,'actual T upper',ns['up'](T,15),'relative',ns['up'](T/eta,12),'good rank',m,'beta',j/10,'fail upper',ns['up'](fail,12),'density term',ns['up'](cv,9),'v L4',ns['up'](ve,9))

# Adapt spectral subspace/threshold to an even source-and-other-innovation
# majorant for Bplus, paying density constants by protected tail layers.
# Keep uniform v L4 bound on good layers; do not price rare spectral failures
# as zero. No random data, choose thresholds on deterministic interval bounds.
@cache
def specs(j):
 th=R(j)/10
 out=[]
 for m in range(6,30):
    beta=th*d/(d-m)
    b=h*h*82**2-h*beta
    if b<=0:continue
    cv=sqrt(1/R(m-2)+R(m)/((m-2)*(m-4)))/(2*b)
    ve=1/(b*R((m-2)*(m-4))**R('.25'))
    out.append((cv.b,ve.b,m,beta.b))
 return out
fails={j:bad(R(j)/10)for j in range(1,40)}
choices=[]
for J in range(8,40):
 for cmax,vmax,m,beta in specs(J):
    cvprev=R(0);total=R(0);ok=True
    for j in range(1,J+1):
       ss=[x for x in specs(j)if x[1]<=vmax]
       if not ss:ok=False;break
       c=min(ss,key=lambda x:float(x[0]))[0]
       if c>cvprev:
           total+=(c-cvprev)*(R(1)if j==1 else fails[j-1])
           cvprev=c
    if ok:choices.append((total.b,vmax,fails[J],J,m,beta))
for eta0 in ('0.00001','0.00003','0.0001','0.0003','0.001','0.003'):
 eta=R(eta0)
 def value(r):
    cv,vv,fail,*_=r
    A=eta*eta*cv+eta*fail;D=eta*(vv*grad4)**2
    return min((((sqrt(D)+sqrt(D+4*A))/2)**2).b,eta.b)
 win=min(choices,key=lambda r:float(value(r)))
 cv,vv,fail,J,m,beta=win;T=value(win)
 print('ADAPT band',eta0,'actual T upper',ns['up'](T,15),'relative',ns['up'](T/eta,12),'cut',J/10,'last rank',m,'last beta',ns['up'](beta,9),'fail',ns['up'](fail,12),'averaged density',ns['up'](cv,9),'v L4',ns['up'](vv,9))
# Direct squared kink fee: area of (eta-|L|)_+^2 equals 2 eta^3/3.
# In the actual two-sign gate average the kink coefficient is exactly 1/2.
for eta0 in ('0.00001','0.00003','0.0001','0.0003','0.001','0.003'):
 eta=R(eta0)
 def value2(r):
    cv,vv,fail,*_=r
    A=R(2)/3*eta**3*cv+eta**2*fail
    D=eta**2*(vv*grad4)**2
    return min((((sqrt(D)+sqrt(D+4*A))/2)**2).b,(eta**2).b)
 win=min(choices,key=lambda r:float(value2(r)))
 T=value2(win)
 print('SQUARED band',eta0,'E tau² upper',ns['up'](T,18),'relative',ns['up'](T/eta**2,12),'16 edge sum of half-kink squared micro',ns['up'](4*T*10**6,9),'cut',win[3]/10)
