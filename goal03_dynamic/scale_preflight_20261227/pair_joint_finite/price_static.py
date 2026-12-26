"""Original exact joint quadratic bound on the frozen pair-only combination.
Proposal optimized in float, final evaluation entirely rational with original outward errors."""
import sys,json,gzip
from pathlib import Path
from fractions import Fraction as F
import numpy as np
from scipy.optimize import minimize
root=Path('/tmp/tirg-active/goal03_dynamic/density_phase_current')
here=Path(__file__).resolve().parent
sys.path.insert(0,str(root))
import bounds as b
z=json.loads(gzip.decompress((here/'grids.json.gz').read_bytes()));low=json.load(open(here/'low.json'))
assert z['x_sha256']==low['solution_sha256']
h=b.high(z); a,m,w=b.joint(z,h)
h['negative_error']*=2 # conservative original finite-lag high-source rounding envelope
source_err=F(json.load(open(here/'audit_static_grid.json'))['source_mean_error_upper_micro'])
M=np.array(a+m,dtype=float);q=M[1:5,1:5]
ix=[0,5];U=M[np.ix_(range(1,5),ix)];Z=M[np.ix_(ix,ix)]-U.T@np.linalg.solve(q,U)
assert Z[0,0]>0 and Z[1,1]>0
energy=b.sq(F(b.bl.read('density_outer/combined')['normalization']['energy']))
shift=energy*(F(low['negative'])+h['negative_error'])+source_err
cost={};limits=[]
for sign in [-1,1]:
 t=sign*np.sqrt(Z[0,0]/Z[1,1]);u=-np.linalg.solve(q,U@np.array([1.,t]));v=np.r_[u,t]
 af=np.array(a,dtype=float);mf=np.array(m,dtype=float);wf=np.array(w,dtype=float);err=float(h['cross_error']);k=float(b.bl.k)
 def obj(x):
  zz=np.r_[1.,x];T=x[-1]
  if sign*T<=0:return 1e12+abs(T)
  I=zz@mf@zz
  if I<0:return 1e12
  return (zz@af@zz+2*abs(T)*err*(abs(1+zz[3])+abs(zz[2]))+(np.sqrt(I)+np.abs(zz)@wf)**2)/(4*k*abs(T))
 ans=minimize(obj,v,method='Powell',options={'maxiter':80,'xtol':1e-8,'ftol':1e-10})
 rr=[round(float(v)*10**7)for v in ans.x];A=np.array([F(1)]+[F(x,10**7)for x in rr],dtype=object);T=A[5]
 assert sign*T>0
 direct=A@a@A;rerr=2*abs(T)*h['cross_error']*(abs(1+A[3])+abs(A[2]));inv=(b.sq(A@m@A)+abs(A)@w)**2
 delta=(direct+rerr+inv)/(4*b.bl.k*abs(T));val=F(low['center'][int(sign>0)])+sign*(delta+shift)
 lim=(b.bl.upward if sign>0 else b.bl.downward)(val);limits.append(lim)
 cost[str(sign)]=dict(params=rr,denominator=10**7,direct=b.bl.upward(direct),inverse=b.bl.upward(inv),charge=b.bl.upward(delta),bound=lim)
out=dict(scope='finite-lag combined static Duhamel source ONLY; dynamic remainder NOT included, no physical lag sign or KL change',weights=low['weights'],center=low['center'],low_high_defect=b.bl.upward(shift),cost=cost,static_source_micro=limits,static_source_positive=F(limits[0])>0,source_grid_mean_fee=b.bl.upward(source_err))
print(json.dumps(out,indent=2));(here/'price.json').write_text(json.dumps(out,indent=2)+'\n')
