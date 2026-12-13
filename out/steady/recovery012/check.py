from fractions import Fraction as F
import numpy as np, math, hashlib
from pathlib import Path
# exact Gaussian controls for the six dimensional ball
def cdf(v,r):
 return 1-sum(math.exp(-r*r/(4*x))*math.prod(x/(x-y) for y in v if y!=x) for x in v)
from scipy.linalg import expm
def alternate(v,r):
 q=np.diag(-.25/np.array(v))
 q+=np.diag(-q.diagonal()[:-1],1)
 return 1-expm(q*r**2)[0].sum()
R=F(3,25);T=F(2,125)
for a in [0.001,1,10]:
 v=np.array([.0008,.0004,.0002])+a
 p=cdf(v,float(R))
 assert abs(p-alternate(v,float(R)))<1e-7
 assert p<=float(R)**2*sum(1/v)/36
# Gaussian nonreversible rotation, five frames
for w in [0,.3,1]:
 H=np.array([[math.cos(w),-math.sin(w)],[math.sin(w),math.cos(w)]])
 C=np.block([[.8**abs(i-j)*np.linalg.matrix_power(H,i-j) for j in range(5)] for i in range(5)])
 J=np.kron(np.eye(5)[::-1],np.eye(2))
 A=C+.2*np.eye(10);B=J@A@J.T
 kl=.5*(np.trace(np.linalg.solve(B,A))-10)
 cap=np.trace((np.eye(10)-J)@C@(np.eye(10)-J).T)/.4
 assert -1e-12<=kl<=cap and (w!=0 or abs(kl)<1e-12)
 print('Gaussian KL and coupling cap',kl,cap)
# enumerated rejection model. Cyclic active motion, no-move shared mass
import itertools
for a in [.3,.01,.00001]:
 K=(1-a)*np.eye(3)+a*np.roll(np.eye(3),1,axis=1)
 E=.7*np.eye(3)+.1
 paths=np.array(list(itertools.product(range(3),repeat=5)))
 p=np.prod(K[paths[:,:-1],paths[:,1:]],axis=1)/3
 L=E[paths[:,None,:],paths[None,:,:]].prod(2)
 y=p@L;z=y.reshape([3]*5).transpose().flatten()
 cap=p@np.sum((E*np.log(E)).sum(1)[paths]-(E[paths]*np.log(E[paths[:,::-1]])).sum(2),1)
 tv=abs(y-z).sum()/2;kl=y@np.log(y/z)
 assert tv<=1-(1-a)**4 and 0<=kl<=cap
 print('rejection',a,tv,kl,cap)
# no new trajectories. 011 inputs and direct calibration reproduction from final package
def digest(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert digest('TIRG_ROADMAP.md')=='4afa4cf707ed823a4f36baf21d9855e16069594067ac223305259613225467a9'
assert digest('TIRG_Phase03_Fixed_Drive_Closeout.zip')=='671cedd1f360276f5bd73b2e9a1c44dde0cd1d4e84351922678258805f4c9397'
import sys,os,json
os.environ['TIRG_PARITY_CONFIG']='CONFIG_PARITY_LONG_BURN_FOLLOWUP.json'
sys.path.insert(0,'f/src')
from parity_reference import P,gibbs,mask,W
from posterior_smoothing import ix,FR
assert (mask*W).sum()==123 and list(FR)==[48,52,56,60,64]
seed=json.loads((P/'refresh_audit/NOISY_TAIL_PLAN.json').read_text())['noise_seed']
x,_=gibbs(np.random.default_rng(seed),96)
v=.01*np.mean(abs(x[(slice(None),*ix)])**2,axis=0)
data=np.load('anchor.npz')
assert np.array_equal(v,data['var'])
for key in data.files:assert np.array_equal(data[key],np.load('replay_anchor.npz')[key])
# energy and derivative upper bounds
assert (F(1,6)-F(9,100)**2/F(2,5))*842>123 and F(9,10)*137>123
assert 29**2<842<30**2
assert F(146,10)**2>F(842,4) and F(23,10)**2>F(1,25)**2*24*137
assert F(294,10)**2>F(100+361+2116,3)
I=3*(1/T+25+15+T*47**2/3)
assert I<345
# exact rational Taylor enclosures for noise probability
def ex(x):
 assert 0<x<18
 lo=sum((-x)**k/math.factorial(k) for k in range(101))
 return lo-x**101/math.factorial(101),lo
u=list(map(F.from_float,v));p=F(1)
for a in u:
 c=math.prod(a/(a-b) for b in u if a!=b)
 p-=max(c*t for t in ex(R**2/(4*a)))
assert p>F(9728,10000) and abs(float(p)-alternate(v,float(R)))<1e-13
assert p-345*R**2/36>F(834,1000)
print('noise, continuous cap, limiting TV gap',float(p),float(345*R**2/36),float(p-345*R**2/36))
for k in ['films','y']:
 z=data[k];print(k,'endpoint norms',np.sqrt(2*np.sum(abs(z[:,0]-z[:,-1])**2,1)))
 if k=='films':print('coupling costs',np.sum(abs(z-z[:,::-1])**2/v,(1,2)))
