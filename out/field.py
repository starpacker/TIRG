from stress import *
from direction_affine_field import capture
from hashlib import sha256
P0,Y,v,O,S=capture(.02,8)
base=np.load("steady/anchor.npz")
assert sha256(base["y"].tobytes()).hexdigest()=="a4fe3f6ca81173332f1a335adc518513b2cfc0f18b9e59224d5939858ba139c6"
assert abs(np.where(O[:,None,None],np.concatenate(Y)[:,::-1],np.concatenate(Y))-base["y"]).max()<1e-11
assert np.array_equal(v,base["var"])
def avg(x):return np.mean(x,axis=(1,2,3))
def sq(x):return dot(x,x)
def test(X,Y,e,h):
 b,f,H=mix_front(X);c,_,Hy=mix_front(Y)
 D=Y-X
 x,y,d,t=map(ifft,[X,Y,D,e])
 z=(x+y)/2
 A=b-c
 a=H-Hy+avg(d**3*z)/12+Hy-H+h/4*(sq(b)-sq(c))
 # H cancellation intentionally check against a separate evaluation
 B=dot(D,A)/2+avg(z*d**3)/12-dot(D-h*b,A)/2-h*sq(A)/4
 J=freq*e+fft(y*y*t/2)
 lhs=(evaluate(X,Y+e,h)[0]+evaluate(X,Y-e,h)[0])/2
 rhs=a+avg(y*(d+h*ifft(c))*t**2/4+t**4/24)-h/4*(sq(J+fft(t**3/6))+sq(fft(y*t*t/2)))
 R=avg(np.sum(ifft(1j*K*X[:,None])**2,axis=1)**2)
 return np.stack((abs(a-B),abs(lhs-rhs),avg(x**4)/(45*sq(X)**2),R/(12.2*dot(X,freq*X)**2),H,Hy,sq(.02*f)/sq(b)),axis=1)
for i,(X,Z,U,films,score) in enumerate(P0):
 h=.001
 rows=[];read=[]
 for j in range(64):
  b,f,H=mix_front(X)
  # capture encodes the physical noise shift inside Z
  e=np.sqrt(2*h)*Z[j]
  prop=X+h*b+e
  mean=X+h*(b+.02*f)
  rows.append(test(X,mean,e-.02*h*f,h))
  take=U[j]<np.minimum(evaluate(X,prop,h)[0],0)
  X=np.where(take[:,None,None,None],prop,X)
  if j+1 in (48,52,56,60,64):read.append(X[(slice(None),*ix)])
 assert abs(np.stack(read,axis=1)-films).max()<1e-11
 q=np.max(rows,axis=0)
 print(q)
 assert q[:,:2].max()<1e-10 and q[:,2:4].max()<1 and q[:,4:6].max()<150 and q[:,6].max()<.243
