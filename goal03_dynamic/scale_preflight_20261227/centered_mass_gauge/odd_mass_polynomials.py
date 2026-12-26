"""Exact centered-sign odd potential and time-even path score source."""
from gauge_moments import *
from functools import cache
from itertools import product,combinations
b=F('.824');g=F('.02');q0=hd.q[O];v=sum(1/x for x in hd.q.values())
c=-b/(1+b*b/2+v/2)
a0=b+c*(1+b*b/2);ae=1+b*c
@cache
def ordinary(H):
 d=len(H)
 if d==1:return c*123-a0*(1+b*b/2)-ae*(b+b**3/6)
 if d==3:
  k=F(sum(hd.K[x]for x in H),3)
  return -a0/6-c*(1+b*b/2+k)/2+ae*(g*k/2-b/2)
 if d==5:
  R=sum(1 for ij in combinations(range(5),2)if total(tuple(H[i]for i in ij))in hd.K)
  return -c*F(R,120)
 return F()
def wick(H):
 d=len(H);z=ordinary(H)
 if d<=3:
  z+=F((d+2)*(d+1),2)*sum(ordinary(tuple(sorted(H+(i,fh.neg(i)))))/hd.q[i]for i in fh.vectors)
 if d==1:
  z+=F(fac(5),fac(1)*fac(2)*4)*sum(ordinary(tuple(sorted(H+(i,fh.neg(i),j,fh.neg(j)))))/(hd.q[i]*hd.q[j])for i in fh.vectors for j in fh.vectors)
 return z
def main():
 B=[[Counter()for _ in range(d+1)]for d in range(4)];E=Counter()
 C=[[Counter()for _ in range(d+1)]for d in range(6)];CE=Counter()
 for W,size in fh.reps():
  d=len(W)
  if d not in(1,3,5):continue
  if d<=3:
   z=(a0+c*v/2)if d==1 else c/6
   add(B,E,d,W,z*fac(d)/multi(W),size)
  z=wick(W)
  add(C,CE,d,W,z*fac(d)/multi(W),size)
 out=dict(cprime=str(c),cprime_float=float(c),A_odd=moments(B,E,'odd mass potential centered sign; linear Wick exactly cancelled'),source_odd=moments(C,CE,'odd time-even mass score drift source, exact signed Wick'))
 (here/'odd_mass_polynomials.json').write_text(json.dumps(out,indent=2)+'\n')
 print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
