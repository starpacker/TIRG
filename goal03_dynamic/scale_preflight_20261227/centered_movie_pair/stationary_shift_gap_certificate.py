"""Rational interval certificate of Gaussian stationarity-shift spectral gap."""
from fractions import Fraction as F
import json
from pathlib import Path
from math import factorial
here=Path(__file__).resolve().parent
class I:
    def __init__(self,a,b=None):
        lo=F(a);hi=F(a if b is None else b);assert lo<=hi;S=10**40;self.a=F((lo*S).__floor__(),S);self.b=F((hi*S).__ceil__(),S)
    def __add__(self,x):
        x=x if isinstance(x,I)else I(x);return I(self.a+x.a,self.b+x.b)
    __radd__=__add__
    def __neg__(self):return I(-self.b,-self.a)
    def __sub__(self,x):return self+-asI(x)
    def __rsub__(self,x):return asI(x)+-self
    def __mul__(self,x):
        x=asI(x);a=[self.a*x.a,self.a*x.b,self.b*x.a,self.b*x.b];return I(min(a),max(a))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=asI(x);assert x.a*x.b>0
        return self*I(1/x.b,1/x.a)
    def lo(self):return float(self.a)
    def hi(self):return float(self.b)
def asI(x):return x if isinstance(x,I)else I(x)
def expneg(x):
    x=F(x);assert 0<=x<2
    term=F(1);s=term
    for k in range(1,41):
        term*=(-x)/k;s+=term
    return I(s-term*x/41,s)
def tr(A):return list(map(list,zip(*A)))
def mm(A,B):return [[sum(a*b for a,b in zip(row,col))for col in zip(*B)]for row in A]
def ident(n):return [[I(i==j)for j in range(n)]for i in range(n)]
def inverse(A):
    n=len(A);W=[a.copy()+b for a,b in zip(A,ident(n))]
    for i in range(n):
        pivot=W[i][i];assert pivot.a>0;W[i]=[a/pivot for a in W[i]]
        for j in range(n):
            if j==i:continue
            x=W[j][i];W[j]=[a-x*b for a,b in zip(W[j],W[i])]
    return [row[n:]for row in W]
def ldl(A):
    n=len(A);L=ident(n);D=[]
    for i in range(n):
        p=A[i][i]-sum(L[i][k]*L[i][k]*D[k]for k in range(i));assert p.a>0
        D.append(p)
        for j in range(i+1,n):L[j][i]=(A[j][i]-sum(L[j][k]*L[i][k]*D[k]for k in range(i)))/p
    return D
def run():
    j=json.loads(Path('/tmp/tirg-active/goal03r4_next/baseline.json').read_text(),parse_float=F)
    ns=j['development']['camera_noise'];s=F(19,20);out=[]
    for k,nu in zip([9,18,45],ns):
        q=F(1487,500)+k;noise=I(nu-F(1,10**15),nu+F(1,10**15));assert noise.a>0
        R=[[expneg(q*F(abs(i-j),250))/q+(noise if i==j else 0)for j in range(5)]for i in range(5)]
        r=[row[:4]for row in R[:4]];cross=[row[1:]for row in R[:4]]
        A=mm(tr(cross),inverse(r));A2=mm(A,A);A4=mm(A2,A2)
        B=mm(mm(A4,r),tr(A4))
        S=[[s*s*r[i][j]-B[i][j]for j in range(4)]for i in range(4)]
        D=ldl(S)
        out.append(dict(K=k,noise_interval=[str(noise.a),str(noise.b)],pivots_lower=[str(d.a)for d in D],pivots_lower_approx=[d.lo()for d in D],max_interval_width=max(d.hi()-d.lo()for d in D)))
    # The certified singular bound .95 for T1^4 gives gap for degree>=4
    # from four-step telescoping and Gaussian homogeneous chaos tensor action.
    gap=(1-s**4)/8
    ret=dict(scope='rational interval certificate for stationary reversible OU CAMERA REFERENCE only; no physical KL or Gate D',sigma_max_upper=str(s),rank4plus_shift_gap_lower=str(gap),gap_approx=float(gap),modes=out)
    print(json.dumps(ret,indent=2));(here/'stationary_shift_gap_certificate.json').write_text(json.dumps(ret,indent=2)+'\n')
if __name__=='__main__':run()
