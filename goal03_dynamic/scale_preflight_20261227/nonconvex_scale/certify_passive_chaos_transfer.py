"""Strict direct passive path polynomial transfer via Gaussian quadratic envelope.
Exact rational density/HS/finite chaos matrix bounds; no sampling."""
from fractions import Fraction as F
from math import factorial,isqrt,ceil
from pathlib import Path
import json
from certify_passive_path_density import ex,sqrtup
from collections import Counter
K=Counter(9*(i*i+j*j+k*k)for i in range(-3,4)for j in range(-3,4)for k in range(-3,4)if i*i+j*j+k*k<=9);N=sum(K.values())
def ldl_pos(A):
    B=[list(row)for row in A];n=len(B);low=None
    for i in range(n):
        q=B[i][i]
        if q<=0:return False,q
        low=q if low is None else min(low,q)
        for j in range(i+1,n):
            for k in range(j,n):
                B[j][k]-=B[i][j]*B[i][k]/q
                B[k][j]=B[j][k]
    return True,low
def endpoint(q,b,s,T):
    x=[F(1)];y=[s]
    for j in range(1,100):x.append(-4*y[-1]/j);y.append((b*x[-2]-2*q*y[-1])/j)
    a=max(F(4),abs(b)+2*q)*T
    tail=a**100/F(factorial(100))/(1-a/101)*max(F(1),abs(s))
    def val(p,t):return sum(z*t**i for i,z in enumerate(p))
    xv,yv=val(x,T),val(y,T)
    # Exact interval subdivision proves x(t)>0 on the full interval.
    minx=None
    for j in range(64):
        lo=T*j/64;hi=T*(j+1)/64
        v=sum(c*(lo if c>=0 else hi)**i for i,c in enumerate(x))-tail
        minx=v if minx is None else min(minx,v)
    assert minx>0
    mult=1-2*s/q;den=mult*(xv-tail if mult>=0 else xv+tail)-2*(yv+tail)/q
    assert den>0
    return sqrtup(1/den,24),minx,den
def hs_mode(q,b,s,T):
    # exact affine expression in e^{-2qT}; preserve cancellation before squaring.
    lo,hi=ex(-2*q*T)
    def func(e):return 4*(b*b*(T/q**3-(1-e)/(2*q**4))+2*b*s*(1-e)/q**3+2*s*s*(1+e)/q**2)
    return max(func(lo),func(hi))
def cert(m,T,d,sH,sW,numericB):
    m,T,sH,sW=map(lambda z:F(str(z)),(m,T,sH,sW));a=m-1;v=sum(F(n)/(m+k)for k,n in K.items());logZ=a*v/2-v*v/8
    aH=a/2-sH/12;cH=sH*sH/24;s=aH/2;w0=-a*N/2;cW=sW*sW/12+sW**3/72;const=cH+T*(w0+cW)
    pref=ex(const-logZ)[1];rows=[];H2=F(0);A2=F(0)
    for k,n in sorted(K.items()):
        q=F(k)+m;b=F(N,4)+a*(m+1+2*k)/4-sW/6-sW*sW/48
        h=hs_mode(q,b,s,T);assert h>=0
        H2+=n*h;A2=max(A2,h)
        M,x,den=endpoint(q,b,s,T);pref*=M**n
        rows.append(dict(K=k,n=n,hs2_upper=float(h),x_lower=float(x),den_lower=float(den),b=str(b)))
    H=sqrtup(H2,24);A=sqrtup(A2,24);assert A<1;rho=1/(1-A);D=rho*H
    # block chaos norm matrix using outward entries and exact LDL upper on spectral norm.
    B=[[F(0)for n in range(d+1)]for j in range(d+1)]
    for n in range(d+1):
        for k in range(n//2+1):
            j=n-2*k
            B[j][n]=sqrtup(F(factorial(n),factorial(j))*rho**j,24)*D**k/(factorial(k)*2**k)
    C=[[sum(B[k][i]*B[k][j]for k in range(d+1))for j in range(d+1)]for i in range(d+1)]
    # Numerical seed selects a rational upper; exact LDL decides validity.
    lam=F(ceil(numericB*1000)+1,1000)
    ok,q=ldl_pos([[((lam*lam)if i==j else F(0))-C[i][j]for j in range(d+1)]for i in range(d+1)])
    while not ok:
        lam+=F(1,1000);ok,q=ldl_pos([[((lam*lam)if i==j else F(0))-C[i][j]for j in range(d+1)]for i in range(d+1)])
    total=sqrtup(pref,20)*lam
    return dict(m=str(m),T=str(T),degree=d,sH=str(sH),sW=str(sW),path_envelope_factor_upper=float(pref),A_HS_upper=str(H),A_mode_op_upper=str(A),rho_upper=float(rho),cov_shift_HS_upper=float(D),chaos_transform_upper=str(lam),min_exact_LDL_pivot=float(q),L2_transfer_upper=str(total),L2_transfer_upper_display=float(total),modes=rows)
def run():
    here=Path(__file__).resolve().parent;data=json.loads((here/'passive_chaos_transfer_screen.json').read_text())['rows'];out=[]
    for r in data:
        a=cert(r['m'],r['T'],r['degree'],r['sH'],r['sW'],r['chaos_transform_norm']);out.append(a);print({k:v for k,v in a.items()if k!='modes'},flush=True)
    (here/'certify_passive_chaos_transfer.json').write_text(json.dumps(dict(scope='strict Hilbert-valued finite-degree OU path polynomial L2 transfer to actual stationary passive; no dynamical error supplied',rows=out),indent=2)+'\n')
if __name__=='__main__':run()
