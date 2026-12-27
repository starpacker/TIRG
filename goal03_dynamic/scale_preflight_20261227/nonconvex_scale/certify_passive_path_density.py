"""Rational interval quadratic Feynman--Kac bound for actual passive stationary path law.
Certifies path L2 density ratio vs stationary OU, original physical drift unchanged."""
from fractions import Fraction as F
from math import isqrt
from collections import Counter
from pathlib import Path
import json
N=123;T=F(2,125);K=Counter(9*(i*i+j*j+k*k)for i in range(-3,4)for j in range(-3,4)for k in range(-3,4)if i*i+j*j+k*k<=9)
def ex(x):
    y=abs(x);s=F(1);t=F(1)
    for j in range(1,100):t*=y/j;s+=t
    t*=y/100;hi=s+t/(1-y/101)
    return(1/hi,1/s)if x<0 else(s,hi)
def sqrtup(x,d=30):
    D=10**d;return F(isqrt((x.numerator*D*D)//x.denominator)+1,D)
def series(q,b,s):
    # coefficients of t^j (x(t),y(t)), recurrence M^j/j!.
    a=[F(1)];v=[s]
    for j in range(1,100):
        a.append(-4*v[-1]/j);v.append((b*a[-2]-2*q*v[-1])/j)
    M=max(F(4),abs(b)+2*q);u=M*T
    tail=u**100/F(mathfactorial(100)) /(1-u/101)*max(F(1),abs(s))
    return a,v,tail
def mathfactorial(n):
    a=1
    for j in range(2,n+1):a*=j
    return a
def point(a,t,r):
    y=F(0)
    for x in a[::-1]:y=y*t+x
    return y-r,y+r
def pos_interval(a,l,h,r):
    # interval bound via coefficient signs, t nonnegative. Exact rational.
    lo=-r;hi=r
    for j,v in enumerate(a):
        if v>=0:lo+=v*l**j;hi+=v*h**j
        else:lo+=v*h**j;hi+=v*l**j
    return lo,hi
def cert(m,sH,sW):
    m=F(m);sH=F(sH);sW=F(sW);p=F(2);a=m-1;q=[F(k)+m for k in K]
    V=sum(F(K[k],1)/(F(k)+m)for k in K);logZ=a*V/2-V*V/8
    aH=a/2-sH/12;cH=sH*sH/24;w0=-a*N/2;cW=sW*sW/12+sW**3/72
    s=p*aH/2;const=p*(cH+T*(w0+cW));pref=ex(const-p*logZ)[1]
    prod=pref;rows=[]
    for k,n in sorted(K.items()):
        qi=F(k)+m;b=p*(F(N,4)+a*(m+1+2*k)/4-sW/6-sW*sW/48)
        ax,ay,tail=series(qi,b,s);xl,xh=point(ax,T,tail);yl,yh=point(ay,T,tail)
        # prove x(t)>0 by interval subdivision; split until all lower endpoints positive
        lows=[]
        for j in range(64):lows.append(pos_interval(ax,T*j/64,T*(j+1)/64,tail)[0])
        minimum=min(lows);assert minimum>0,(k,float(minimum))
        mult=1-2*s/qi
        den=mult*(xl if mult>=0 else xh)-2*yh/qi;assert den>0
        M=sqrtup(1/den);prod*=M**n
        rows.append(dict(K=k,n=n,x_path_lower=float(minimum),denominator_lower=float(den),one_coordinate_M_bound=float(M),series_tail=float(tail)))
    upper=sqrtup(prod,12)
    return dict(m=str(m),p=2,sH=str(sH),sW=str(sW),path_L2_upper=str(upper),path_L2_upper_display=float(upper),path_chi2_upper=float(upper*upper-1),rows=rows)
if __name__=='__main__':
    import time
    t=time.time()
    rows=[cert('1.5','5.480','5.532'),cert('1.75','5.974','6.034'),cert('2.974','8.936','9.029')]
    out=dict(scope='exact rational comparison for full original stationary passive path law on T=.016; no observed response or KL bound by itself',rows=rows,elapsed=time.time()-t)
    Path(__file__).with_suffix('.json').write_text(json.dumps(out,indent=2)+'\n');print([{k:v for k,v in r.items()if k!='rows'}for r in rows],flush=True)
