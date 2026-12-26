"""Exact full G=C+P+S_third vector moment bound from original cubic orbits."""
from conditional_lift import *
sys.path.insert(0,str(root/'density_hodge_second'))
import four,mass
from math import ceil,comb
U=10**45
def main():
 B=[[Counter()for _ in range(d+1)]for d in range(5)]
 E=Counter()
 for W,size in fh.reps():
  n=len(W);d=n-1;k=fh.neg(W[0]);H=W[1:]
  C=(hd.e0 if k==O else F()) if d==0 else hd.e1 if d==1 else hd.g(k,*H) if d==2 else F(-1,6) if d==3 else F()
  p=C+fh.P(k,H)+S[W]
  for j in set(W):
   R=list(W);R.remove(j);R=tuple(R)
   coef=p*fac(d)/multi(R)
   z=size*coef*coef*wc(R);E[d]+=z
   v=ceil(U*z/fac(d))
   for l in range(d+1):
    for T in combinations(R,l):B[d][l][mass.label(total(T))]+=v
 H=[[{p:F(z,U*mass.orbits(p)*comb(d,l))for p,z in a.items()}for l,a in enumerate(n)]for d,n in enumerate(B)]
 N={p:mass.orbits(p)for n in H for a in n for p in a}
 for d in range(5):
  for l in range(d+1):
   z=sum(v*N[p]for p,v in H[d][l].items())*fac(d)
   assert E[d]<=z<=E[d]+F(1,10**35)
 z=four.fourth(H,N)
 y=[four.ur(x)for x in z]
 v=four.transfer(H,four.transfer(H,y));g8=sum(x*x for x in v);g4=sum(z)
 g2=sum(E.values());mu2=g2+tr.sigma*tr.sq(sum(z[1:]))
 mu4=g4+tr.sigma*tr.sq(g8-g4*g4)if g4*g4*(1+tr.sigma**2)<=g8 else tr.sq((1+tr.sigma**2)*g8)
 out=dict(scope='full physical stationary G moment upper, valid also for hidden projection',gamma2=fmt(g2),gamma4=fmt(g4),gamma8=fmt(g8),true_L2=fmt(tr.sq(mu2)),true_L4=fmt(tr.sq(tr.sq(mu4))),rank={str(d):fmt(E[d])for d in E})
 print(json.dumps(out,indent=2),flush=True)
 (here/'G_moments.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
