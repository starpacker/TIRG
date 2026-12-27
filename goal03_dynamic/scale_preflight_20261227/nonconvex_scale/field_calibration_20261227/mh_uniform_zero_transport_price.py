"""Real original active source cap exception and zero-mode path transport amplitude.
Reuses collaborator signed/current.py static force and source radius bounds.
No acquired physical or auxiliary trajectories.
Usage: python -B script /path/to/TIRG_Phase03_signed
"""
from pathlib import Path
from fractions import Fraction as F
from math import floor
from scipy.special import ndtri
import sys
assert len(sys.argv)==2
archive=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(archive/'src'))
import current as C
R=C.R;iv=C.iv;h=C.h;tv=C.pref[64][1];sqrt=C.sqrt
# Even force tail under H(.9), using original normal-completion and Mills.
def Q(x,n):
    a,b,c,d=R(0),R(1),R(1),x
    for i in range(1,n+1):a,b,c,d=b,x*b+i*a,d,x*d+i*c
    return b*iv.exp(-x*x/2)/(d*sqrt(2*iv.pi))
p=C.act[90][0]
q=R(floor(-ndtri(float((p/2).b))*1e7)-1)/10**7
assert 2*Q(q,31)>p
bad=R(0)
for i in range(48,65):
    s=sqrt(R(i)*R('.9')/32)
    assert q>s
    bad+=Q(q-s,18)+Q(q+s,18)
bad+=tv
C.out('force-cap exception across all original 17 states',bad,n=18) if False else print('force cap exception all states',bad.b)
# total shift C<=h sum over accepted edges average capped f0, Jensen.
gg=sum(1-1/u for u in C.Q);sd=C.sd;m2=gg*gg+sd*sd
j4=4*sqrt(m2)+sqrt(16*m2+sd**4)
summ=R(0)
for i in range(48,65):
    er=C.radius(i)[0] if i<64 else C.dens(R('.9')/32,C.radius(63))[0]
    M2=gg**2+2*gg*er*sd+sd**2+er*j4
    w=R('.5')if i in (48,64)else R(1)
    summ+=w*M2
C2=(R('.02')*h)**2*16*summ
assert C2<R('.12')**2
C2+=R('.12')**2*tv
print('true capped total shift C squared upper',C2.b,'c_i squared upper',(C2/4).b)
print('uniform caps max C=.12 max |c_i|=.06')
# Same coordinate map for one hidden nonzero conjugate pair k, if 2k outside R.
# Component cap independent of that pair. Separate maps only (not simultaneous).
from itertools import product
W=[k for k in product(range(-3,4),repeat=3)if sum(a*a for a in k)<=9]
K={k:9*sum(a*a for a in k)for k in W}
B=iv.exp(R('.54'))/R('.62632568')
es=[]
for i in range(48,65):
 er=C.radius(i)[0]if i<64 else C.dens(R('.9')/32,C.radius(63))[0]
 es.append((R('.5')if i in (48,64)else R(1),er))
factor=h*h*16/4*sum(w*(B+er*sqrt(15*B))for w,er in es)
seen={}
for k in W:
 if k<=tuple(-a for a in k)or sum(a*a for a in k)<=2:continue
 orbit=tuple(sorted(map(abs,k)));qvar=F(0)
 for l in W:
  m=tuple(a-b for a,b in zip(k,l))
  if m in K:qvar+=4*(F(1,100)*(K[l]+K[m]-K[k]))**2/((F('1.6')+K[l])*(F('1.6')+K[m]))
 v=R(qvar.numerator)/qvar.denominator
 upper=factor*v+R('.06')**2*tv
 if orbit not in seen:seen[orbit]=upper
print('single high pair translation max-in-time squared upper per orbit')
for o,v in sorted(seen.items()):print(o,v.b)
