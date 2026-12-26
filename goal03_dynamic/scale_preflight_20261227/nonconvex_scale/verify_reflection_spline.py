"""Independent exact check via local polynomial interpolation, not proposal coefficient code."""
from fractions import Fraction as Q
from pathlib import Path
from math import comb
import json
j=json.loads(Path(__file__).with_name('reflection_spline.json').read_text())
d=[Q(x,j['slope_den'])for x in j['slope_num']];h=Q(j['dx']);R=Q(j['R']);l=Q(j['lambda_exact'])
assert len(d)==j['verified_cells']+1 and d[0]==1 and d[-1]>0 and all(x>=y for x,y in zip(d,d[1:]))
assert (len(d)-1)*h==R
f=Q(0);M=None
# At t=0,1/4,1/2,3/4,1 evaluate exact polynomial and solve for Bernstein coefficients.
for i,(d0,d1) in enumerate(zip(d,d[1:])):
    A=[]
    for k in range(5):
        t=Q(k,4);r=(i+t)*h;fp=d0+(d1-d0)*t;ff=f+h*(d0*t+(d1-d0)*t*t/2)
        val=4*(d1-d0)/h+(Q(5,4)*r-r**3/18)*fp+l*ff
        A.append([Q(comb(4,b))*t**b*(1-t)**(4-b)for b in range(5)]+[val])
    for k in range(5):
        ix=next(i for i in range(k,5)if A[i][k]);A[ix],A[k]=A[k],A[ix]
        v=A[k][k];A[k]=[z/v for z in A[k]]
        for i2 in range(5):
            if i2!=k:
                v=A[i2][k];A[i2]=[x-v*y for x,y in zip(A[i2],A[k])]
    mm=max(r[-1]for r in A);M=mm if M is None else max(M,mm)
    assert mm<=0
    f+=h*(d0+d1)/2
assert M==Q(j['max_Bernstein_exact'])
assert d[-1]*(R*R/18-Q(5,4))>=l
print('independent exact replay',len(d)-1,'cells,',5*(len(d)-1),'coefficients; max',M,'lambda',l,'inverse slope',float(1/d[-1]))
