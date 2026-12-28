"""Analytic high-moment envelope for signed force-line gate derivative.
Purpose: tail price for future mathematical IID bounded integration, no population sign claim."""
from mh_weak_B_one_edge_gate_bound import *
def upper_dict():
 c0=integrated_choice(True);U=defaultdict(lambda:defaultdict(F));V=defaultdict(F);UC=defaultdict(F);VV=defaultdict(lambda:defaultdict(F));VGG0=defaultdict(F)
 for t in tri:
  for l,r in enumerate(t):
   p,q=t[(l+1)%3],t[(l+2)%3];co=c0[l]/len(tri)
   U[122-r][tuple(sorted((p,q)))]+=co
   U[122-p][tuple(sorted((r,q)))]-=co
   U[122-q][tuple(sorted((r,p)))]-=co
   V[(p,q,r)]-=co/2;V[(q,p,r)]-=co/2
   UC[tuple(sorted(t))]+=co*(int(Q[r])-int(Q[p])-int(Q[q]))
 Us=defaultdict(F);VGs=defaultdict(F);Vtotal=F(0)
 for pol in U.values():
  for d,val in normpoly(pol).items():Us[d]+=val
 for (p,q,r),co in V.items():
  Vtotal+=co*co*s[r];VV[122-p][tuple(sorted((q,r)))]+=co*int(Q[q]);VGG0[tuple(sorted((p,q,r)))]+=co*int(Q[p])*int(Q[q])
 for pol in VV.values():
  for d,val in normpoly(pol).items():VGs[d]+=val
 return Us,{1:Vtotal},normpoly(UC),VGs,normpoly(VGG0),set(U)
def Gnl_cached(p,ids,cache):
 if "eig" not in cache:
  lin=F(0);cub=F(0)
  for k in ids:
   lin+=M*M*s[k]/4
   for i in range(123):
    for j in range(123):
     l=ix.get(tuple(W[k]-W[i]-W[j]))
     if l is not None:cub+=s[i]*s[j]*s[l]/6
  cache["eig"]=(lin,cub)
 lin,cub=cache["eig"]
 return cap**(I(1)/p)*(I(p-1)**I('.5')*iv.sqrt(fi(lin))+I(p-1)**I('1.5')*iv.sqrt(fi(cub)))
def calc():
 Us,Vs,UGq,VGq,VGGq,ids=upper_dict();cache={}
 def uu(p):return lpnorm(Us,p)
 def vv(p):return lpnorm(Vs,p)
 def Gn(p):return Gnl_cached(p,ids,cache)
 def ug(p):return lpnorm(UGq,p)+uu(2*p)*Gn(2*p)
 def vg(p):return lpnorm(VGq,p)+vv(2*p)*Gn(2*p)
 def vgg(p):return lpnorm(VGGq,p)+2*lpnorm(VGq,2*p)*Gn(2*p)+vv(2*p)*Gn(4*p)**2
 def um(p):return uu(p)+2*h*vg(p)
 # beta Hermite probabilities max: half E|He_j|, use exact c1,c2 and simple c3.
 c1=1/iv.sqrt(2*iv.pi);c2=2*iv.exp(-I(1)/2)/iv.sqrt(2*iv.pi);c3=iv.sqrt(6)/2
 out=[]
 for p in(2,4,8,12):
  # exact conditional Gaussian line w0 bound via orthogonal complement: centered quadratic trace cancels the Hermite constant.
  # Holder in source x, force direction normalized disappears; beta≤1.
  f=flp(2*p);a0=f*(h/sig*ug(2*p)+h*h/sig*vgg(2*p)+pm(p)*um(2*p)+sig*I(p-1)*iv.sqrt(2)*vv(2*p))
  a1=f*(um(2*p)+2*sig*pm(p)*vv(2*p));a2=sig*f*vv(2*p)
  B0=c1*a0+c2*a1+c3*a2
  # outer under importance weighted nu, normalized weight density cap
  norm=cap**(1-I(1)/p)*B0
  # tail bound at ideal IID zero-exceedance count p0≈-log(delta)/N (valid with exp inequality)
  budgets=[]
  for N0 in(65536,262144,1048576,4194304):
   eps=iv.log(I(1000))/N0
   budgets.append(dict(ideal_nodes=N0,tail_abs_bound_if_zero_exceedance=up(norm*eps**(1-I(1)/p))))
  out.append(dict(p=p,physical_line_Lp_upper=up(B0),weighted_mathematical_outer_Lp_upper=up(norm),a0=up(a0),a1=up(a1),a2=up(a2),budgets=budgets))
 return out
if __name__=='__main__':
 out=dict(scope='rigorous conservative envelope for true gate derivative line estimator, no population integration or statistical result',rows=calc())
 (Path(__file__).parent/'MH_WEAK_B_GATE_OUTER_MOMENT.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
