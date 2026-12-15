"""All 64 calendar prefixes at one fixed cap."""
from calendar_bound import *
def remote(c,stop):
 begin=F('3.008')
 if c*begin>=stop:return R(0)
 end=stop/c
 # cap <= 2.56. Use all available monotone tails up to normalized 14.
 knots=[begin]+sorted({t for t,p in c18.stops if begin<t<end})+[end]
 ans=R(0)
 for x,y in zip(knots,knots[1:]):
  p=c18.probability(x)
  z=seed(p)-10
  assert 2*cdf(z)>rr(p)
  h=rr(y*c)
  u=grid_up(iv.sqrt(2*h))
  ans+=rr((y-x)*c)*iv.exp(2*h)*(2*cdf(z-2*u))
 return ans
def rows(stop):
 terms=build()
 for n in range(1,65):
  c=F(n,64)
  early=gronwall(terms,c)
  late=layer(c,stop)+remote(c,stop)
  u2=early*rr(c)**2+late
  u=iv.sqrt(u2)
  v=iv.sqrt(u2+1-iv.exp(-2*rr(c*mu)))
  print(n,'ratio',float((u/rr(c)).b),'bounds',float(u.b),float(v.b),flush=True)
  yield n,u,v
if __name__=='__main__':
 seq=list(rows(F('2.24')))
 assert all(u<R('.2287')*n/64 for n,u,v in seq)
 assert seq[-1][1]<R('.228682') and seq[-1][2]<R('.500514')
 def unit(x):
  n=int(float(x.b)*1.e8)+1
  assert R(n)/10**8>x
  return n
 lines='n,Uminus1_1e8,V_1e8\n'+''.join(f'{n},{unit(u)},{unit(v)}\n' for n,u,v in seq)
 path=here/'prefix.csv'
 if path.exists():assert path.read_text()==lines
 else:path.write_text(lines,encoding='ascii')
