"""Independent replica U-statistics for conditional mass derivative numerator (development only)."""
import numpy as np,json,itertools
from pathlib import Path
here=Path(__file__).resolve().parent
out=[]
for seed in (202612270456,202612270457):
 V=np.load(here/f'paired_{seed}.npz')['values']
 rows=[]
 for i in range(4):
  a=V[:,:,i,0];ap=V[:,:,i,1];m=V[:,:,4,0];mp=V[:,:,4,1]
  n=a.shape[1]
  def inner(x,y):
   return ((x.sum(axis=1)*y.sum(axis=1)-(x*y).sum(axis=1))/(n*(n-1)))
  aa=inner(a,a);ad=inner(a,ap);dd=inner(ap,ap)
  # centered empirical derivative numerator conditional mean: ap*m-a*mp;
  # unbiased square with four distinct draws, no dividing by estimated m.
  ij=list(itertools.permutations(range(n),4))
  N=np.zeros(len(a))
  for j,k,l,h in ij:N+=(ap[:,j]*m[:,k]-a[:,j]*mp[:,k])*(ap[:,l]*m[:,h]-a[:,l]*mp[:,h])
  N/=len(ij)
  def s(x):return [float(x.mean()),float(x.std(ddof=1)/np.sqrt(len(x)))]
  rows.append(dict(policy=i,conditional_signed_square=s(aa),conditional_signed_derivative_square=s(dd),conditional_cross=s(ad),conditional_posterior_derivative_numerator_square=s(N)))
 out.append(dict(seed=seed,rows=rows))
print(json.dumps(out,indent=2));(here/'conditional_ratio_screen.json').write_text(json.dumps(out,indent=2)+'\n')
