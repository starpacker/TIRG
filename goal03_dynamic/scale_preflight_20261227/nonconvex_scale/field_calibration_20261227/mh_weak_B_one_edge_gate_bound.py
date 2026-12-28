"""Sample-free Cauchy prices for actual one-edge B gate correction.
Exact Gaussian Wick norms for visible orbit polynomials; physical quartic moment envelopes.
"""
from mh_weak_B_short_time_selection import *
from mpmath import iv
from math import nextafter,inf
from collections import defaultdict
from itertools import product
iv.dps=40;I=iv.mpf
def up(x):return nextafter(float(x.b),inf)
s=[1/(F(int(k))+F(7,10))for k in K];M=sum(s);cap=iv.exp(fi(F(3,2)*F(7,10)**2))/I('.7532717187253563')
N=I(123);h=I('.001');sig=iv.sqrt(2*h);rmax=I('.0664526566644');KL=I('.00883191115549')
def pm(p):
 f=1
 for j in range(1,p,2):f*=j
 return I(f)**(I(1)/p)
def gaussLp(var,p):return iv.sqrt(fi(var))*pm(p)
def xfield(p):return cap**(I(1)/p)*gaussLp(M,p)
def force_chaos(weights):
 mean0=sum(F(9*int(W[i]@W[i]),50)*s[i] for i in range(123))*weights[61]
 v2=2*sum(c*c*s[i]*s[j]*weights[k]**2 for k,lst in fcoef.items()for i,j,c in lst)
 return mean0,v2
def flp(p,power=0):
 mm,vv=force_chaos([F(int(q))**power for q in Q])
 return cap**(I(1)/p)*(abs(fi(mm))+I(p-1)*iv.sqrt(fi(vv)))
def glp(p):
 var=sum((F(int(q))+M/2)**2*v for q,v in zip(Q,s));cube=M**3/6
 return cap**(I(1)/p)*(gaussLp(var,p)+I(p-1)**I('1.5')*iv.sqrt(fi(cube)))
def Gqfield(p):return cap**(I(1)/p)*gaussLp(sum(F(int(q))**2*v for q,v in zip(Q,s)),p)
def Gnlp(p):return cap**(I(1)/p)*(fi(M/2)*gaussLp(M,p)+I(p-1)**I('1.5')*iv.sqrt(fi(M**3/6)))
def Gnl_restricted(p,ids):
 lin=F(0);cub=F(0)
 for k in ids:
  lin+=M*M*s[k]/4
  for i in range(123):
   for j in range(123):
    l=ix.get(tuple(W[k]-W[i]-W[j]))
    if l is not None:cub+=s[i]*s[j]*s[l]/6
 return cap**(I(1)/p)*(I(p-1)**I('.5')*iv.sqrt(fi(lin))+I(p-1)**I('1.5')*iv.sqrt(fi(cub)))
def normpoly(poly):
 # E |real/conjugate-compatible Wick polynomial|² using its own Hermitian coefficient map
 wick=defaultdict(F)
 for t,c in poly.items():
  for u,m in wickify(t,s).items():wick[u]+=c*m
 sd=defaultdict(F)
 for t,c in wick.items():
  norm0=F(1)
  for n in Counter(t).values():norm0*=factorial(n)
  for k in t:norm0*=s[k]
  sd[len(t)]+=c*c*norm0
 return sd
def lpnorm(sd,p):
 return cap**(I(1)/p)*sum(I(p-1)**(I(d)/2)*iv.sqrt(fi(q))for d,q in sd.items())
def fieldscalar(power):
 p=defaultdict(F)
 for k,lst in fcoef.items():
  for i,j,c in lst:p[tuple(sorted((i,j,122-k)))]+=c*F(int(Q[k]))**power
 return normpoly(p)
def integrated_choice(damped):
 c0=list(C)
 if damped:
  D=[1-F(1,1000)*(F(k)+F(17,10))for k in (9,18,45)]
  c0=[c0[l]*sum((D[(l+1)%3]*D[(l+2)%3])**j*D[l]**(3-j)for j in range(4))/4 for l in range(3)]
 return c0
def calc(damped):
 c0=integrated_choice(damped);U=defaultdict(lambda:defaultdict(F));L=defaultdict(lambda:defaultdict(F));V=defaultdict(F);UC=defaultdict(F);VG0=defaultdict(lambda:defaultdict(F))
 # gradient U·delta and L·delta; V quadratic delta coefficient as symmetric tensor.
 qconst=F(0)
 for t in tri:
  for l,r in enumerate(t):
   p,q=t[(l+1)%3],t[(l+2)%3];co=c0[l]/len(tri)
   U[122-r][tuple(sorted((p,q)))]+=co
   U[122-p][tuple(sorted((r,q))) ]-=co
   U[122-q][tuple(sorted((r,p))) ]-=co
   # V represented with ordered pair (p,q), symmetric coefficients split exactly
   V[(p,q,r)]-=co/2;V[(q,p,r)]-=co/2
   for i,j,cc in fcoef[p]:L[122-q][tuple(sorted((i,j,r)))]+=co*cc
   for i,j,cc in fcoef[q]:L[122-p][tuple(sorted((i,j,r)))]+=co*cc
   UC[tuple(sorted(t))]+=co*(int(Q[r])-int(Q[p])-int(Q[q]))
 # U dot Qx sign already above. For V Qx, compute vector explicitly; V entries correspond bilinear delta.
 Us=defaultdict(F);Ls=defaultdict(F);LG=defaultdict(F);VGG0=defaultdict(F)
 for pol in U.values():
  for d,val in normpoly(pol).items():Us[d]+=val
 for k0,pol in L.items():
  for d,val in normpoly(pol).items():Ls[d]+=val
  for t,c in pol.items():LG[tuple(sorted(t+(122-k0,)))]+=c*int(Q[k0])
 # V norm HS with same (p,q) determines r, norm linear variance exactly
 Vs=defaultdict(F);VV=defaultdict(lambda:defaultdict(F))
 for (p,q,r),co in V.items():
  Vs[(p,q)]+=co*co*s[r]
  VV[122-p][tuple(sorted((q,r)))]+=co*int(Q[q]);VGG0[tuple(sorted((p,q,r)))]+=co*int(Q[p])*int(Q[q])
 Vtotal=sum(Vs.values());VGs=defaultdict(F)
 for pol in VV.values():
  for d,val in normpoly(pol).items():VGs[d]+=val
 # ||G_nl|| ordinary field bounds; U,L,V use full orbit; h U·G linear Q part exactly, nonlinear via Holder.
 g2=iv.sqrt(I(int(sum(Q)))+N/2*cap*fi(M))
 U2=lpnorm(Us,2);U4=lpnorm(Us,4);L2=lpnorm(Ls,2);L4=lpnorm(Ls,4);V2=lpnorm({1:Vtotal},2);V4=lpnorm({1:Vtotal},4)
 ids=set(U) | set(L);G4r=Gnl_restricted(4,ids);G8r=Gnl_restricted(8,ids)
 UG=lpnorm(normpoly(UC),2)+U4*G4r
 VG=lpnorm(VGs,2)+V4*G4r
 # crude G^T V G using Holder L4,L8 and restricted G bound (full G valid)
 VGG=V2*glp(8)**2 # would require V4 not V2 for Holder (1/4+1/8+1/8=1/2)
 VGG=lpnorm(normpoly(VGG0),2)+2*lpnorm(VGs,4)*G4r+V4*G8r**2
 W2=h*UG+h*h*VGG+sig*U2+2*h*sig*VG+2*iv.sqrt(I(2))*h*V2
 # Cq = -L·Delta; drift L·G conditional expectation, variance exact noise norm.
 # use L4*G4 for actual source drift, split exact expectation via Gibbs integration by parts
 LG2=lpnorm(normpoly(LG),2)+L4*G4r
 C2=h*LG2+sig*L2
 EV=F(0)
 for l in range(3):EV+=2*F(1,50)*abs(c0[l])*int(K[tri[0][l]])*s[tri[0][l]]
 meanC=h*cap*fi(EV);rejectC=iv.sqrt(KL)*C2
 return dict(damped=damped,U_L2=up(U2),L_L2=up(L2),V_L2=up(V2),UG_L2=up(UG),VG_L2=up(VG),LG_L2=up(LG2),Gnl_visible_L4=up(G4r),W_L2=up(W2),C_L2=up(C2),C_ungated_mean_abs=up(meanC),C_rejected_abs=up(rejectC),C_total_abs=up(meanC+rejectC))
# gate-gradient scalar first (Taylor first) and second term coarse rigorous L2 on accepted M
# field noise is Gaussian at each site variance N; isolate mean and off-diagonal contractions
def fgrad_bound():
 f4=flp(4);f6=flp(6);f8=flp(8);G4=glp(4);G6=glp(6);G8=glp(8);x4=xfield(4);x6=xfield(6);x8=xfield(8)
 # Taylor derivative ∫ f φ δ² and ∫ f δ³, separate conditional Gaussian modes 
 # delta=-hG+sig Z; ||integral g Z||_2 <= ||g||_2, ||integral g :Z²:||_2 <= sqrt(2N)||g||_2
 fX_scalar=lpnorm(fieldscalar(0),2)
 fG_scalar=f4*G4
 term1=h*h*f8*x8*G8**2+2*h*sig*f6*x6*G6+sig*sig*(N*fX_scalar+iv.sqrt(2*N)*f4*x4)
 # for cubic Z contraction use exact count max bound <=N² for each output, plus 9N²
 term2=h**3*f8*G8**3+3*h*h*sig*f6*G6**2+3*h*sig**2*(N*fG_scalar+iv.sqrt(2*N)*f4*G4)+sig**3*iv.sqrt(15*N*N)*flp(2)
 # exact scalar leading harmonic contraction, source difference, plus quartic part via accepted marginals
 lin=lpnorm(fieldscalar(2),2)+h*(lpnorm(fieldscalar(3),2)+flp(4,2)*Gnlp(4))+sig*flp(2,2)
 nonlin=flp(4,1)*Gnlp(4)+f8*x8*x8*Gqfield(8)/2+f8*x8*x8*Gnlp(8)/2
 Fgrad=term1/4+term2/6+h*(lin+nonlin)/2
 return dict(Taylor_first=up(term1/4),Taylor_second=up(term2/6),harmonic=up(h*lin/2),nonlinear=up(h*nonlin/2),fgrad_L2=up(Fgrad)),Fgrad
if __name__=='__main__':
 fg,Fgrad=fgrad_bound();out=[]
 for d in (False,True):
  r=calc(d);r['gate_derivative_abs_upper']=up(Fgrad*I(str(r['W_L2'])));out.append(r)
 result=dict(scope='sample-free analytical upper displays with directed interval; physical MH one-edge gate remainder prices only; no positive coefficient declared from insufficient bound',fgrad=fg,rows=out)
 (Path(__file__).parent/'MH_WEAK_B_ONE_EDGE_GATE_BOUND.json').write_text(json.dumps(result,indent=2)+'\n');print(result)
