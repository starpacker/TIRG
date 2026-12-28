"""Exact arithmetic for source-only Gaussian rank, actual disconnected source and true auxiliary rank lower. No physical integration."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
A=[F('.083712'),F('.083830')];B=[F('.047734'),F('.047763')];C=[F('.020851'),F('.020855')]
def out(x):return {'exact':str(x),'display':float(x)}
def rows(a,b,c):return [[36*(a*a+2*a*b),-108*a*b-36*a*a],[72*(b*c+a*c+a*b),-126*b*c-108*a*c-54*a*b]]
def interval(v):return min(v),max(v)
def mul(x,y):return interval([a*b for a,b in product(x,y)])
def subtract(x,y):return x[0]-y[1],x[1]-y[0]
vv=[rows(*x) for x in product(A,B,C)]
bounds=[[interval([r[i][j] for r in vv])for j in range(2)]for i in range(2)]
det=subtract(mul(bounds[0][0],bounds[1][1]),mul(bounds[0][1],bounds[1][0]))
assert det[0]>0
frob2=sum(max(abs(l),abs(h))**2 for row in bounds for l,h in row)
# simple rational upper bound 1.132, sigma min strictly>.0393
assert frob2<F('1.132')**2 and det[0]/F('1.132')>F('.0393')
mod=[p for p in product(range(-3,4),repeat=3)if sum(i*i for i in p)<=9]
N=len(mod);TrK=sum(9*sum(i*i for i in p)for p in mod)
I=F(TrK+N)+F(N,2)*F('4.37358222603')
t=A[0]/(3+A[0]);Y=16*t*t/I;U=18*Y;G=2*(9*A[0]+18*B[0]+45*C[0])
Gaussian={}
for m in [F(1),F('2.974')]:
 norm=[];raw=[]
 for K in [(9,9,18),(9,18,45)]:
  L=[k+m for k in K];s=F(sum(K));j=-2*(s-sum(k*l for k,l in zip(K,L))/sum(L)); prod1=1/(L[0]*L[1]*L[2]); norm.append([s,j]);raw.append([prod1*s,prod1*j])
 d=norm[0][0]*norm[1][1]-norm[0][1]*norm[1][0];dr=raw[0][0]*raw[1][1]-raw[0][1]*raw[1][0]
 assert d>0 and dr>0
 Gaussian[str(m)]={'normalized':[[out(x)for x in r]for r in norm],'raw':[[out(x)for x in r]for r in raw],'det_normalized':out(d),'det_raw':out(dr),'cond_upper_normalized':out(sum(x*x for r in norm for x in r)/d),'cond_upper_raw':out(sum(x*x for r in raw for x in r)/dr)}
result={'scope':'actual powers inherited from previously verified original collaborator R3 certificate conditions; disconnected source matrix only, not total. Auxiliary source and frozen-generator response matrix det lower uses exact actual original R3 Fisher/Poincare. No sampling.', 'P_intervals':[list(map(str,x))for x in (A,B,C)],'disconnected_bounds':[[[out(x)for x in z]for z in row]for row in bounds],'disconnected_det':list(map(out,det)), 'disconnected_sigma_min_lower':'0.0393', 'N':N,'TrK':TrK,'actual_fisher_upper':out(I),'Y_a_sq_lower':out(Y),'U_lower':out(U),'G_lower':out(G),'actual_aux_det_lower':out(G*U),'gaussian':Gaussian}
Path(__file__).with_name('AMA_SOURCE_BUDGET.json').write_text(json.dumps(result,indent=2)+'\n')
print('aux det',out(G*U),'disc det',list(map(out,det)))
