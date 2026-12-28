"""Exact rational bc signed curvature preflight, no physical paths."""
from fractions import Fraction as F
from math import factorial
import json
from pathlib import Path
a,b,h=F('41.948'),F('95.948'),F('.004')
curv=F('.0002227004111624599296')
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[1],x[1]-y[0]
def mul(x,y):
 z=[i*j for i in x for j in y];return min(z),max(z)
def scalar(c,x):return mul((c,c),x)
def div(x,y):
 assert y[0]>0
 return mul(x,(1/y[1],1/y[0]))
def primitive(v,t,m):
 assert 0<=v*t<1
 def z(n):return sum((-v)**k*t**(k+m+1)/factorial(k+m+1) for k in range(n+1))
 return z(21),z(22)
def I(t,m):return scalar(1/(b-a),sub(primitive(a,t,m),primitive(b,t,m)))
def C(t):return add(I(t,-1),scalar(a+b,I(t,0)))
c=div(C(2*h),C(h));D=sub(I(2*h,0),mul(c,I(h,0)))
Q1=sub(I(2*h,1),mul(c,I(h,1)))
Q2=add(I(2*h,2),mul(c,I(h,2)));target=scalar(curv,D)
assert D[0]>0 and Q1[0]>0
out={}
for k,v in [('c',c),('D',D),('Q1',Q1),('Q2_abs_triangle_upper',Q2),('target',target)]:
 out[k]={'exact':list(map(str,v)),'display':list(map(float,v))}
out['S1_only_threshold_lower']=float(target[0]/Q1[1]);out['M2_only_threshold_lower']=float(target[0]/Q2[1])
out['notes']='original R3 certified bc curvature, exact mathematical coefficients; S1,M2 actual fees unpaid; Q2 absolute triangle bound'
Path(__file__).with_name('BC_SIGNED_ODE_BUDGET.json').write_text(json.dumps(out,indent=2)+'\n')
print({k:v['display'] if isinstance(v,dict)else v for k,v in out.items()})
