"""True original source cap and displacement bounds, all 64 preparation+movie
steps, from existing protected force table and untruncated trajectory energy.
"""
from pathlib import Path
from mpmath import iv
import sys
assert len(sys.argv)==2
root=Path(sys.argv[1]).resolve()
src=root/'shell_dec/price.py';ns={'__file__':str(src)}
exec(compile(src.read_text().split('for k in (1,3,5):')[0],str(src),'exec'),ns)
R=ns['R'];sqrt=iv.sqrt;up=ns['up'];h=ns['h'];n=123;c=ns['c'];force=ns['force']
iv.dps=55
def prob_from_log(p,r):
 if p<=r:return R(1)
 return iv.exp(-(sqrt(p)-sqrt(r))**2)
clock=[(R(j)/100,prob_from_log(ns['neglog'](j),R(j)/100))for j in ns['grid']]
def transfer(p):
 d=-iv.log(p)
 return min([R(1).b]+[(prob_from_log(d,r)+tail).b for r,tail in clock])
def passive_D(d):
 if d<=3:return force[max(20,min(300,int((R(d)*100+R('.000001')).a)))][0].b
 u=sqrt(d/3)
 return (force[300][0]*u**R('61.5')*iv.exp(-(u-1)*sqrt(3/c)/2)).b
def trueD(d):return transfer(passive_D(d))
Qenergy=R(500);rad=R('.48');Fcap=R('7.5')
v=sum(1/R(q)for q in ns['Q'].values())
L=82+(sqrt(v*Qenergy)+sqrt(n)*rad)**2/2
assert h*L<R('1.999') # DG >= I; I-h DG norm <= 1-h
# Full Q-energy under old Gibbs is dominated by bare standard Gaussian norm².
pE=iv.exp(-(Qenergy-n-n*iv.log(Qenergy/n))/2)
badE=transfer(pE);badF=trueD(R('.9'))
print('Q cap',up(Qenergy,3),'force cap',up(Fcap,3),'memory radius',up(rad,3),'Hessian norm max',up(L,12))
print('true source Q energy cap failure per step',up(badE,30),'force cap per step',up(badF,30),'64 source union',up(64*(badE+badF),30))
# All histories, whether accept or reject: on the good event every shift cap
# is inactive, and |c| <= h sum ||f||. Upper true E D from protected source
# force table, plus outer rare unbounded moment as in collaborator proof.
grid=[R(j)/100 for j in range(20,301)]+[R(j)for j in (4,5,6,8,10,15,20,30,40,50,75,100,150,200,250)]
amp=1+R('.55')*c*81**2*24/32
EH=amp**64*(R(n)/2+72+64*(R('5.5')*(n+144)+72))
D2=4*c*EH**2
far=D2*sqrt(trueD(R(250)))
Dmean=grid[0]+sum((r-l)*trueD(l)for l,r in zip(grid[:-1],grid[1:]))+far
print('true original all-times E D upper',up(Dmean,12),'far',up(far,25))
for m in (16,48,64):
 # Cauchy across time, no independence, and no arbitrary continuation of cap event.
 rms=m*h*sqrt(Dmean/(16*h))
 capr=h*Fcap*(1-(1-h)**m)/h
 print('steps',m,'true good memory norm L2 upper',up(rms,12),'deterministic good memory norm upper',up(capr,12))
# Auxiliary H(.9): force is physically clipped on both sign branches. If
# the realized physical Q energy <=300, the other reconstructed source is
# within (sqrt(300)+2 sqrt(82)*.48)^2 irrespective of sign posterior.
Qgood=R(300);Qother=(sqrt(Qgood)+2*sqrt(82)*rad)**2
Lboth=82+(sqrt(v*Qother)+sqrt(n)*rad)**2/2
assert h*Lboth<R('1.999')
p300=iv.exp(-(Qgood-n-n*iv.log(Qgood/n))/2)
bad300=transfer(p300)
print('both sign Q energy via true branch',up(Qother,12),'Hessian',up(Lboth,12),
      'true per-source exception',up(bad300,25),'64 union',up(64*bad300,25))
# H(.9) density relative passive at i<=64 has deterministic clock bound
# 64*.9/32 variance, so use Gaussian LR completion for Q-energy event.
# The projector cap bound pertains to capped comparison, not original true.
from scipy.special import ndtri
from math import floor
def Qtail(x,n=31):
 a,b,c1,d=R(0),R(1),R(1),x
 for i in range(1,n+1):a,b,c1,d=b,x*b+i*a,d,x*d+i*c1
 return b*iv.exp(-x*x/2)/(d*sqrt(2*iv.pi))
z0=R(floor(-ndtri(float((p300/2).b))*1e7)-1)/10**7
assert 2*Qtail(z0,31)>p300
aux=R(0)
for i in range(64):
 s=sqrt(R(i)*R('.9')/32)
 aux+=Qtail(z0-s,18)+Qtail(z0+s,18) # even source event
print('aux H(.9) both branch union via Gaussian completion',up(aux,25))
