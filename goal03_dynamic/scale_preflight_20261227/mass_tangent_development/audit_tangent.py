"""Independent central difference of actual discrete mass perturbation and conditional Wick means."""
from mass_tangent import *
from martingale_tangent import fg
rng=np.random.default_rng(202612270410)
X=np.repeat((realnoise(rng,4)/np.sqrt(q))[None],3,axis=0);H=np.zeros_like(X)
eps=2e-5
A=X.copy();B=X.copy()
for j in range(20):
 z=realnoise(rng,4)
 X,H=step(X,H,z,.001);A,_=step(A,np.zeros_like(A),z,.001,eps);B,_=step(B,np.zeros_like(B),z,.001,-eps)
err=np.max(abs((A-B)/(2*eps)-H))
assert err<1e-8
# exact finite cubature for proper Gaussian polynomial conditional means up to degree four.
# coordinates for six distinct observed Fourier modes, audit each f or g polynomial individually via 3-point cubature for at most two complex modes.
# use independent Gauss-Hermite three point rule (exact moments 0..5) for real/imag components.
cs=np.array([-np.sqrt(3/2),0,np.sqrt(3/2)]);ws=np.array([1/6,2/3,1/6])
import itertools
for k in ca:
 assert k!=122-k
m=X[:,:1];h=H[:,:1];var=.0005*np.ones(123)
expect=fg(m,h,var)
# all fg columns have ≤2 distinct complex modes, verify one-at-a-time exact cubature
modeslist=[(ca[2],),(ca[0],ca[1]),(ca[0],),(ca[1],),(ca[0],),(ca[2],),(ca[1],),(ca[2],)]
# A resonance f/g and ad/ac/dc
pairs=[(0,0,(ca[2],)),(1,0,(ca[0],ca[1]))]
for j,(i,k) in enumerate([(ca[0],ca[1]),(ca[0],ca[2]),(ca[1],ca[2])],1):
 pairs.extend([(0,j,(i,)),(1,j,(k,))])
for j in range(3):
 k,l=[i for i in range(3)if i!=j]
 pairs.extend([(0,j+4,(cb[j],)),(1,j+4,(cb[k],cb[l]))])
maxerr=0.
for j,k,ids in pairs:
 z=np.zeros((3,1));zd=np.zeros_like(z);z=z.astype(complex);zd=zd.astype(complex)
 for word in itertools.product(range(3),repeat=2*len(ids)):
  w=np.prod(ws[list(word)]);N=m.copy()
  for i,u in enumerate(ids):
   v=np.sqrt(var[u])*(cs[word[2*i]]+1j*cs[word[2*i+1]])
   N[...,u]+=v;N[...,122-u]+=v.conjugate()
  b=fg(N,h);z+=w*b[...,j,k];zd+=w*b[...,j+2,k]
 maxerr=max(maxerr,float(np.max(abs(z-expect[...,j,k]))),float(np.max(abs(zd-expect[...,j+2,k]))))
assert maxerr<1e-12
print('PASS mass tangent finite difference',err,'conditional Gaussian cubature',maxerr,'all',len(pairs),'polynomial channels')
