"""Audit the conditional polynomial against the older independent sparse construction."""
from conditional import *
from exact import basis,orbit
from scalar import a,b,c,e
from dual import load
for k in [3,4]:
 G,t,d=form(k)
 norm=basis(k)
 loc={p:j for j,p in enumerate(norm)}
 high=[p for p in load(5)[0] if zero not in p and len(p)<=k]
 ix=[loc[min(orbit(p))] for p in high]
 fac=np.array([np.sqrt(float(norm[p]))*2.**round(-.5*np.log2(float(norm[p]*(t[i] if p else 1)))) for i,p in enumerate(high)])
 A=np.load(here10/f'poly{k}.npz')['A'].astype(float)/2**40
 worst=0
 for j,(vac,diag) in enumerate(zip((a,b,-c,-e),(-r/2,0,r*r/4,0))):
  test=-G[j].toarray()
  test[np.diag_indices(len(t))]+=diag-int(j==0)
  test[0,0]+=float(vac)+int(j==0)
  worst=max(worst,abs(A[j][np.ix_(ix,ix)]-fac[:,None]*fac[None,:]*test).max())
 print('cap',k,'coefficient disagreement',worst)
 assert worst<1e-10
