"""Free all 5 camera-frame blocks with at most one hold via 66 active steps in an auxiliary 112-step law.
Physical movie law unchanged: suffix after observed t=64 integrated out.
Uses collaborator's verified exact moment and force-tail archive, no sampling.
Usage: python -B mh_five_frame_one_hold_price.py /path/to/TIRG_Phase03_overlap/matched
"""
from pathlib import Path
import sys
from fractions import Fraction as F
from math import floor
from functools import cache
from scipy.special import ndtri
assert len(sys.argv)==2
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
import verify as V
R=V.R;iv=V.iv;exp=V.exp;rr=V.rr
h=R('.001');rscale=R(66)/64
# One extra H(.9) transition, old independent normal-completion formula
# at source step 64. Retain more conservative old TV64 in total.
def Q(x,n=18):
 assert x>0
 a,b,c,d=R(0),R(1),R(1),x
 for i in range(1,n+1):a,b,c,d=b,x*b+i*a,d,x*d+i*c
 return b*exp(-x*x/2)/(d*iv.sqrt(2*iv.pi))
@cache
def z(k):
 p=V.force[k];x=R(floor(-ndtri(float((p/2).b))*1e7)-1)/10**7
 assert 2*Q(x,31)>p
 return x
def shifted(k,i):
 b=iv.sqrt(R(9*i)/320);x=z(k)
 assert b<x
 return Q(x-b)+Q(x+b)
extra=R(0)
for i in (64,65):
 extra+=shifted(300,i)
 for k in range(90,300):
  extra+=shifted(k,i)/(80*iv.sqrt(iv.pi)*(iv.sqrt(R(k+1))+iv.sqrt(R(k))))
tv=R('4.719787e-12')+extra
print('extra two-step TV at sources64/65',V.show(extra,24),'total 66',V.show(tv,24))
# Recompute LLR tail with actual 66 active proposals (same max-field event and
# old protected single-state force table), not silently use 64-step clock.
def rough():
 S=V.S
 amp=1+R('.55')*S*24*81**2/32
 EH=amp**66*((R(123)/2+8)+112*(R('5.5')*(123+16)+8))
 assert EH<R('1e10')
 R4=(24*EH)**R('.25');D=iv.sqrt(S*81**2*24*EH/32);G=82*R4+123*R4**3/6
 xi=iv.sqrt(R(139));v=132*D*(xi+D+2*iv.sqrt(h/2)*G+D/2)
 assert v<R('1e18')
 return v
def shellbounds(phi):
 levels=[F('1.6')]+[F(i,10)for i in range(17,31)]+[F(i,10)for i in range(31,101)]+[F(i)for i in range(11,101)]
 def beyond(r,T):return 2*exp(r-(T-r)**2/(32*r))*16*r/(T-r)
 r0=rscale*rr(levels[0])
 ell=beyond(r0,V.b);moment=exp(r0)*phi(32)**16
 for a,c in zip(levels[:-1],levels[1:]):
  d=V.exponent(a);r=rscale*rr(c);assert d>2*r
  zz=(iv.sqrt(d)-iv.sqrt(r))**2
  T=r+iv.sqrt(32*r*(zz+r+iv.log(2)))
  ell+=exp(-zz)*max(R(0),T.b-V.b)+beyond(r,T)
  moment+=min((phi(16*i)**16*exp(-zz+d/i)).b for i in (2,3,4,5,6) if d*(i-1)**2>r*i**2)
 d=V.exponent(F(100));r=rscale*100
 tail=exp(-(iv.sqrt(d)-iv.sqrt(r))**2)
 ell+=rough()*tail**(R(5)/6)
 return ell,moment,tail
u=V.common_u();a=V.costs((1,2,0));b=V.costs((2,1,0))
for p in range(2,97,2):assert abs(a(p)-b(p))<R('1e-28')
def phiu(p):return R(3)**(R(1)/p)*a(p)
ell,moment,tail=shellbounds(phiu)
print('66-clock LLR tail, phi^16, extreme',V.show(ell,22),V.show(moment,22),V.show(V.Bcap*tail,22))
total=R(0);unclip=R(0)
def eh4(rad):
 sd=R('.012')*iv.sqrt(sum(1/R(1+k)**2 for k in V.K.values()))
 ev=sd+iv.sqrt(u[4]/4+u[6]/24+u[8]/576)
 od=iv.sqrt(u[2]+u[4]/3+u[6]/36)
 # Complete four proposal innovations conditional on source t-2.
 s=R('.9')/8
 return iv.sqrt(V.ch(s)-1+V.ch(s)*(ev+rad)**2+V.sh(s)*(od+rad)**2)
for t in (48,52,56,60,64):
 # Earliest source t-2, latest accepted neighbor at t+2.
 rho=iv.sqrt(V.ch(R(50)*R('.9')/32)-1)if t==48 else eh4(V.pref[t-2])
 # Three disjoint flags: no hold, one hold before, one hold after.
 c2=phiu(2)**2+rho*phiu(4)**2+tv
 c4=phiu(4)**4+rho*phiu(8)**4+tv
 c3=iv.sqrt(c2*c4)
 price=c2/2+c3/6+R('.052')*c4+3*moment+V.Bcap*tail
 total+=price
 m=(24*R('1e10'))**R('.25')
 far=(4000*m**3)**2*tail**(R(4)/5)
 unclip+=c2+moment+far
 print('frame',t,'even radius, union phi², local KL',*[V.show(x,19) for x in (rho,c2,price)])
 # Under passive stationarity, conditional consecutive holds are geometric:
 # eligibility P=(1-r)^2(1+2r), complement <= (9/8) r.
 p0=R('0.066167537271941')*R(9)/8
 nonfree=p0+rho*iv.sqrt(p0*(1-p0))+tv
 # The event is invariant under sign; even-weight transfer with centered event.
 print('  original active nonfree probability upper',V.show(nonfree,12),'passive upper',V.show(p0,12))

print('five-frame one-hold full hidden-layer local KL upper',V.show(total+ell,18))
print('five-frame phi², direction mean-square, JS upper',*[V.show(x,18)for x in (unclip,unclip/4,unclip/8)])
