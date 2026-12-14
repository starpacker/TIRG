# Certify only the surrogate defined by stored binary64 coefficients.
from analyze import *
from fractions import Fraction as F
from mpmath import iv
from math import comb
iv.dps=55
R=iv.mpf
def real(x):
 return R(x.numerator)/x.denominator
def power(c):
 a,b=[1],[0,1];r=[F(0)]*len(c)
 for v in c:
  for i,t in enumerate(a):r[i]+=v*t
  a,b=b,[x-(a[i] if i<len(a) else 0) for i,x in enumerate([0]+[2*t for t in b])]
 return r
def val(p,t):
 y=0
 for v in reversed(p):y=y*t+v
 return y
def integral(B):
 C0=int(B[0,0])
 z=[[F(float(v)) for v in row] for row in B]
 z[0][0]-=C0
 p=[power(row) for row in z]
 cuts=[F(-1),F(0),F(1)]
 for row,r in zip(z[1:],p[1:]):
  assert abs(row[1])>sum(j*j*abs(v) for j,v in enumerate(row) if j>1)
  a,b=F(-1),F(1)
  if val(r,a)*val(r,b)>=0:continue
  for _ in range(70):
   c=(a+b)/2
   if val(r,c)*row[1]>0:b=c
   else:a=c
  cuts.append((a+b)/2)
 assert sum(abs(x) for row in z for x in row)<40
 slope=sum(j*j*abs(x) for row in z for j,x in enumerate(row))
 assert slope<48
 out=R(0)
 cuts=sorted(cuts)
 for a,b in zip(cuts,cuts[1:]):
  mid=(a+b)/2;h=(b-a)/2
  if not h:continue
  f=[sum(u) for u in zip(p[0],*[q for q in p[1:] if val(q,mid)<0])]
  m=[h**j*sum(f[k]*comb(k,j)*mid**(k-j) for k in range(j,len(f))) for j in range(len(f))]
  assert sum(abs(x)*2**j for j,x in enumerate(m))<70
  d=[real(v*j) for j,v in enumerate(m)]
  e=[iv.exp(real(m[0]))]
  for k in range(1,201):e.append(sum(d[j]*e[k-j] for j in range(1,min(k+1,len(d))))/k)
  out+=2*real(h)*sum(v/(1+2*j) for j,v in enumerate(e[::2]))
 assert out>R('1e-8')
 # pointwise log error <=48*2^-70 from a displaced cut
 err=R(48)*2**-70
 rem=2*iv.exp(70)*R(2)**-200
 ans=C0+iv.log(out+R([-1,1])*rem)+R([-1,1])*err
 return ans
def run(i):
 h,a=inputs(i)
 file=here/f'coeff{i}.npy'
 co=np.array([C.chebfit(h[1:],v[1:],11).T for b in a for v in b])
 np.save(file,co)
 ll=[integral(v) for v in np.load(file)]
 c=int(float(ll[0].mid))
 f,b=[iv.log(iv.exp(x-c)+iv.exp(y-c)) for x,y in (ll[:2],ll[2:])]
 print(i,f-b,flush=True)
if __name__=='__main__':
 for i in range(8):
  if not (here/f'piece{i}.npy').exists():break
  run(i)
