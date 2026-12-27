"""A single fair opposite-drive proposal at the same true physical source.
Exact common-candidate kernel price, including real rejection. No new samples.
Not a full active-filter or 4-step direction KL bound.
"""
from pathlib import Path
import sys
from mpmath import iv
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve()
src=root/'shell_dec/price.py';ns={'__file__':str(src)}
exec(compile(src.read_text().split('for k in (1,3,5):')[0],str(src),'exec'),ns)
R=ns['R'];sqrt=iv.sqrt;up=ns['up'];h=ns['h'];force=ns['force'];n=123;c=ns['c']
sys.path.insert(0,str(root/'src'));import current as C
iv.dps=50
ev=max(C.radius(i)[0].b for i in range(48,64))
tv=max(C.pref[i][1].b for i in range(48,64))
def ppass(d):
 if d<=3:
   i=int((R(d)*100).a)
   return force[max(20,min(300,i))][0].b
 u=sqrt(R(d)/3)
 return (force[300][0]*u**R('61.5')*iv.exp(-(u-1)*sqrt(3/c)/2)).b
def ldprob(logp,r):
 if logp<=r:return R(1)
 return iv.exp(-(sqrt(logp)-sqrt(r))**2)
# Real source law vs passive is the true likelihood on previous path.
# Split on accumulated half-clock A_i and use stopped exponential martingale.
rgrid=[R(j)/100 for j in ns['grid']]
clock=[(r,ldprob(ns['neglog'](j),r))for j,r in zip(ns['grid'],rgrid)]
def ptrue(d):
 p=ppass(d);dd=-iv.log(p)
 candidate=[R(1).b,(p+ev*sqrt(p)+tv).b]
 for r,clocktail in clock:
   candidate.append((ldprob(dd,r)+clocktail).b)
 return min(candidate)
def g(d):
 d=R(d);u=d/32
 # KL Bregman with p/q >= exp(-u/2), and exact proposal chi squared cosh(u)-1.
 t=iv.exp(u/2)*(iv.cosh(u)-1)/2 if hasattr(iv,'cosh') else iv.exp(u/2)*((iv.exp(u)+iv.exp(-u))/2-1)/2
 return min((d/64).b,t.b)
# Monotone integration of g(D); source tail beyond 250 priced by actual
# untruncated physical energy recurrence and Cauchy, not just TV.
grid=[R(j)/100 for j in range(20,301)]+[R(j)for j in (4,5,6,8,10,15,20,30,40,50,75,100,150,200,250)]
amp=1+R('.55')*c*81**2*24/32
EH=amp**64*(R(n)/2+72+64*(R('5.5')*(n+144)+72))
# J<=2 H, D<=c J^2. Physical true H L72 inherited.
D2=4*c*EH**2
far=(D2*sqrt(ptrue(R(250)))/64).b
main=g(grid[0]);tail=R(0)
for l,r in zip(grid[:-1],grid[1:]):
 tail+=(g(r)-g(l))*ptrue(l)
print('source even radius',up(ev,12),'TV',up(tv,18))
for d in ('.2','.3','.5','.7','1','2','3','10','50','250'):
 print('D> threshold',d,'protected true source probability',up(ptrue(R(d)),45))
print('single-step source averaged fair sign raw-proposal KL bound micro',up((main+tail+far)*10**6,12),'main',up(main*10**6,12),'tail',up(tail*10**6,12),'far',up(far*10**6,20))
# For realistic visible force, exact conditional gate comparison:
# observed candidate V and flag. chi2 decomposes into external visible ratio
# plus hidden gate covariance squared / A(1-A), with no cross.
from math import prod
from itertools import product
W=ns['W'];Q=ns['Q'];gam={k:1/(R(Q[k])+R('.6'))for k in W}
def fvisvar(cam):
 V=set(cam+[tuple(-i for i in k)for k in cam])
 return 2*sum((R('.18')*sum(a*b for a,b in zip(k,l)))**2*gam[k]*gam[l]for k in W for l in W if tuple(a+b for a,b in zip(k,l))in V)
# E He2^8 = sum binomial(8,j)(-1)^(8-j) E Z^(2j).
from math import comb
H8=sum(comb(8,j)*(-1)**(8-j)*prod(range(1,2*j,2))for j in range(9))
assert H8>0
# Reverse cumulative tail once, then reuse for both cameras and thresholds.
suffix=[R(0)]*len(grid)
for i in range(len(grid)-2,-1,-1):
 suffix[i]=suffix[i+1]+(g(grid[i+1])-g(grid[i]))*ptrue(grid[i])
for label,cam in [('A',[(1,0,0),(-1,-1,0),(1,2,0)]),('B',[(1,0,0),(-1,-1,0),(2,1,0)])]:
 var=fvisvar(cam);M2=R('2.74')*15*var**2*(16*h)**2
 M4=R('2.74')*R(H8)/16*var**4*(16*h)**4
 vals=[]
 for cap in [R(j)/100 for j in range(25,101)]:
    pref=(M2+ev*sqrt(M4)+cap*cap*tv)*g(cap)/cap**2
    # upper via total force tail; g(D) monotone.
    farcap=g(cap)*ptrue(cap)+suffix[int((cap*100+R('.00001')).a)-20]+far
    vals.append(((pref+farcap).b,cap))
 val,cap=min(vals,key=lambda q:float(q[0]))
 print(label,'direct six-coordinate Gaussian proposal-only KL micro',up(val*10**6,12),'force variance (tight Gaussian)',up(var,12),'cap',up(cap,3))
