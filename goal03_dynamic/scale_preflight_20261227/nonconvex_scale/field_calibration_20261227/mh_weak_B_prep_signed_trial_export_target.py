"""Frozen source trial h_avg and full-orbit F_trial in new Gaussian Wick basis."""
from mh_weak_B_prep_krylov import *
from collections import defaultdict
from pathlib import Path
import os
TARGET=float(os.environ.get("TIRG_PREP_TARGET","1.8"))
def translate(pol):
 # Original normalized z_old has variance ratio q=(K+1.7)/(K+TARGET) under ν_new.
 q=(K+1.7)/(K+TARGET)
 acc=defaultdict(float);ab=defaultdict(float)
 def rec(t,left,c):
  if not t:
   tu=key(left);c*=np.prod(np.sqrt(q[list(tu)])) if tu else 1.
   acc[tu]+=c;ab[tu]+=abs(c);return
  p=t[0];rec(t[1:],left+(p,),c)
  for j,r in enumerate(t[1:]):
   if p+r==122:rec(t[1:j+1]+t[j+2:],left,c*(q[p]-1))
 for t,c in pol.items():rec(t,(),c)
 return {t:(c,ab[t])for t,c in acc.items()if c or ab[t]}
def main():
 tr=np.load(HERE/'MH_WEAK_B_CHARGED_TRIAL_8351_11.npz');F=polynomial_F(tr,True)
 M,D,b=[tr[k]for k in ('h_M','h_D','h_b')];Kh=np.eye(len(b0))-solve(M,D,assume_a='pos');bh=solve(M,b,assume_a='pos');H=np.zeros((61,len(b0)))
 for j in range(60):H[j+1]=Kh@H[j]+bh
 hc=H[[48,52,56,60]].mean(0);ph=defaultdict(float)
 for a,m in zip(hc,base_maps()):
  for t,c in m.items():ph[t]+=a*c
 for name,P in [('H',ph),('F',F)]:
  pp=translate(P)
  with open(HERE/f'MH_PREP_SIGNED_{name}.txt','w')as f:
   print(len(pp),file=f)
   for t,(c,a) in pp.items():
    assert sum(int(W[i,j]) for i in t for j in [])==0 if False else all(sum(int(W[i,j])for i in t)==0 for j in range(3))
    print(len(t),*(list(t)+[0]*(5-len(t))),format(c,'.17g'),format(a,'.17g'),file=f)
  print(name,'norm',math.sqrt(sum(c*c*norm(t)for t,(c,a)in pp.items())),len(pp),flush=True)
if __name__=='__main__':main()
