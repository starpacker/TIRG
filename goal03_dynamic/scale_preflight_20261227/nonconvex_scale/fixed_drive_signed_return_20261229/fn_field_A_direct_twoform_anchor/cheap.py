from pathlib import Path
import json
from math import factorial,prod,isqrt
root=Path(__file__).resolve().parent.parent
src=root/'fn_field_A_direct_current_anchor/raw.py';env={'__file__':str(src)}
exec(src.read_text().split('# actual gamma projection divergence')[0],env)
globals().update({k:v for k,v in env.items()if not k.startswith('__')})
S=defaultdict(F)
for rr,vv in json.load(open(root/'tirg_actual_score_weighted_residual/SHIFTED_PHYSICAL_SCORE_TRIAL.json'))['terms']:
 w=tuple(map(tuple,rr));v=F(vv);S[w]+=v
 if len(w)==3:
  for i,j in combinations(range(3),2):
   if w[i]==neg(w[j]):S[(w[3-i-j],)]+=v*s(w[i])
def nword(w):return tuple(sorted(neg(k)for k in w))
def es(w):return S.get(nword(w),0)*norm(w)
def direct(A,B):
 z=F(0)
 for w,v in A.items():
  for r,u in B.items():
   for q,c in wigprod(w,r):
    if len(q)<=3:z+=v*u*c*es(q)
 return z
Df,Dg,Bf,Bg=Dword(Fa),Dword(G),Bword(Fa),Bword(G)
es0=sum(v*es(w)for w,v in VB.items())
es1=(direct(Df,Bg)-direct(Dg,Bf))/lam(fg)
def sqrtup(x,D=10**12):return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
def rootup(x,p,D=10**12):
 lo=0;hi=D
 while hi**p<x*D**p:hi*=2
 while hi-lo>1:
  m=(hi+lo)//2
  if m**p>=x*D**p:hi=m
  else:lo=m
 return F(hi,D)
def mul(A,B):
 C=[0]*(len(A)+len(B)-1)
 for i,a in enumerate(A):
  for j,b in enumerate(B):C[i+j]+=a*b
 return C
def H(n):
 a=[1];b=[0,1]
 if n==0:return a
 for i in range(1,n):
  x=[0]+b
  for j,v in enumerate(a):x[j]-=i*v
  a,b=b,x
 return b
def ratio(n):
 p=H(n);p=mul(mul(p,p),mul(p,p))
 return F(sum(v*prod(range(1,i,2)) for i,v in enumerate(p)if i%2==0),factorial(n)**2)
def L4(A):
 # complex vector scalar: circular charge implies real/imag same norm; for complex actual bound via Minkowski on two squares.
 rr=defaultdict(F)
 for w,v in A.items():rr[len(w)]+=v*v*norm(w)
 return sum(rootup(ratio(n),4)*sqrtup(x)for n,x in rr.items())
vb=sqrtup(sqn(VB))+(L4(Df)*L4(Bg)+L4(Dg)*L4(Bf))/lam(fg)
# physical sT V magnitude e error using gamma density cap; signed expectation only
ch=((expiv(-lam(G)*h)[0]-expiv(-lam(Fa)*h)[1])/(lam(Fa)-lam(G)),(expiv(-lam(G)*h)[1]-expiv(-lam(Fa)*h)[0])/(lam(Fa)-lam(G)))
q={'scope':'exact gamma signed source mean of actual divergence-free anchor plus rigorous gamma L2 upper by homogeneous Wick rank kurtosis; actual projection/transport unpaid',
 'gamma_sT_V_Wgamma':str(es0),'gamma_sT_V_delta_adjustment':str(es1),'gamma_sT_V_WT':str(es0+es1),
 'gamma_sT_V_WT_display':float(es0+es1),'half_stationary_reference_interval':[float(v*(es0+es1))for v in ch],
 'fourth_norm_caps':{k:float(L4(A))for k,A in [('DF',Df),('DG',Dg),('BF',Bf),('BG',Bg)]},
 'gamma_VWT_L2_upper':str(vb),'gamma_VWT_L2_upper_display':float(vb),
 'actual_e_fee_full_upper':float(2*F('2.256')*sqrtup(F('9.665'))*vb*ch[1])}
print(json.dumps(q,indent=2));Path(__file__).with_name('CHEAP_LEDGER.json').write_text(json.dumps(q,indent=2)+'\n')
