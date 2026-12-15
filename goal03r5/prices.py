"""Conditional contamination and stationary diagnostic at original h."""
from filtering import *
from mpmath import iv
iv.dps=36
R=iv.mpf
m=R('.001771');v=R('2.413e-7')
# Upper recursion for E S^4, no independence assumption on the clock.
x=R(0)
for j in range(48):
 x+=12*(2*j*m*m+iv.sqrt(v*x)+v+m*m)
D2=iv.sqrt(x/6)
Dc=iv.sqrt(32*(96*m*m+iv.sqrt(v*x)))
assert D2<R('.17') and Dc<R('.13')
print('second burn and cross',D2,Dc)
mass=2.670105867352688
Q=mass+np.array([9,45,18,18])
F=kron([basis(z) for z in Q])
d=Path(__file__).parent
Z=np.load(d/'weights.npz')
for row in [(0,2,1,1),(1,0,1,1)]:
 i=np.ravel_multi_index(row,(5,)*4)
 w=(F[i]-F[624-i])/2
 print('row',row,'gaussian gg and gp',w@Z['finite'])
 # L2 of unnoised statistic from static Gibbs marginal dominance
 B=iv.sqrt(24)/(iv.sqrt(10*46)*19)
 for j,q in zip(row,(9,45,18,18)):
  if j not in (0,4):
   t=(R('2.670105867352688')+q)/250
   B*=2+iv.exp(t)+iv.exp(-t)
 print('L2 price, second burn and cross prices',*[float(t.b) for t in (B,D2*B,Dc*B)])
 for n in (3,4):
  data=np.load(d/f'mom{n}.npy')
  vals=w@data
  print('cap, passive, 5, 6, paired5, paired6',n,*vals,*(vals[1:]-vals[0]))
