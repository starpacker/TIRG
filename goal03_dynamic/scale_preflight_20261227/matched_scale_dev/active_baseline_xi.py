"""Actual centered active zero-mode connected variance bracket via comparison 1D marginal.
Use original stationary-LSI / density-steady-chi exact adapted drift envelope. No scale claim.
"""
import os,sys,json
from pathlib import Path
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['MKL_NUM_THREADS']='1'
here0=Path(__file__).resolve().parent
sys.path.insert(0,'/tmp/tirg-active/goal03_dynamic/density_steady_chi')
from estimate import *
from math import factorial,comb
# interval polynomial Jensen lower conditional normalized on nonzero modes
r,v,z=weights(0);t=F(5);Rcut=F('3.5')
logmg=-sum(n*iv.log(rr(1-2*t/r[i]))for i,n in count.items())/2
phi=rr(F('10.25')/2*Rcut**3)*iv.exp(logmg+rr(t*(F(B*B,40)-Rcut**2)))
def fun(x):return rr(conditional(x,1,0,r)-m*(x-b)**2/2)-phi
lower=interpolate(fun)
# same upper polynomial choices from initial chi proof
opts=[expoly(1,t0)[0]for t0 in (-1,0,1,2,4,8)]
h=F(1,125);H=rr(h)
def curv(c):return sum(j*(j-1)*B**(j-2)*abs(c[j])for j in (2,3,4))
CM=[curv(c)for c in opts];lm=curv(lower)
lo=[R(0)for _ in range(4)];hi=[R(0)for _ in range(4)] # Z, positive y, negative y, y²
for j in range(-125*B,125*B):
    x=F(j,125);xx=x+h;y=x-b;yy=xx-b
    ub=min((iv.exp(at(c,rr(x))),iv.exp(at(c,rr(xx))),C)for c,C in []) if False else None
    # safe lower/upper constant intervals. Curvature bound from extrema of chord.
    upv=min((iv.exp(max(at(c,rr(x)).b,at(c,rr(xx)).b)+C*H*H/8)).b for c,C in zip(opts,CM))
    lov=iv.exp(min(at(lower,rr(x)).a,at(lower,rr(xx)).a)-lm*H*H/8).a
    weightslo=[F(1),max(F(0),y),max(F(0),-yy),F(0)if y<=0<=yy else min(y*y,yy*yy)]
    weightshi=[F(1),max(F(0),yy),max(F(0),-y),max(y*y,yy*yy)]
    for k in range(4):
        lo[k]+=(lov*rr(weightslo[k])*H).a;hi[k]+=(upv*rr(weightshi[k])*H).b
# tails upper via original origin curvature determinant envelope and linear exponent
c=-sum(n*iv.log(rr(weight(i)/q[i]))for i,n in count.items())/2
for sign in (-1,1):
    def f(s):
        xx=sign*(s+B);return c+rr(origin(xx)-m*(xx-b)**2/2)
    a=interpolate(f);assert all(j<0 for j in a[1:])
    C0=iv.exp(a[0]);dec=-a[1];d=rr(F(B)+abs(b))
    upper=[]
    for pwr in (0,1,2):
        upper.append(C0*sum(comb(pwr,j)*d**(pwr-j)*factorial(j)/dec**(j+1)for j in range(pwr+1)))
    hi[0]+=upper[0].b;hi[1 if sign>0 else 2]+=upper[1].b;hi[3]+=upper[2].b
scale=iv.sqrt(rr(m)/(2*iv.pi));lo=[(v*scale).a for v in lo];hi=[(v*scale).b for v in hi]
# normalize; use existing tighter Z global lower/upper
zl=max(lo[0],R('.999999999999999975373'));zu=min(hi[0],R('1.028258800444136230504'))
meanl=lo[1]/zu-hi[2]/zl;meanu=hi[1]/zl-lo[2]/zu
vl=lo[3]/zu-max(abs(meanl),abs(meanu))**2
vu=hi[3]/zl
assert vl>0
# true connected zero variance & measured proper complex nonzero Fourier covariance via anisotropic Talagrand.
D=R('.000122430');dz=iv.sqrt(2*D/R('.996'));dk=iv.sqrt(D/R('6.486'))
true0lo=(iv.sqrt(vl)-dz)**2;true0hi=(iv.sqrt(vu)+dz)**2
# comparison nonzero mode S from L2 density radius <=sqrt(1.156698...-1), Eγ |Y_k|²=v_k, var=v_k².
rad=iv.sqrt(R('1.156698114261')-1);vv=R(1)/R('11.974')
v1lo=vv*(1-rad);v1hi=vv*(1+rad)
true1lo=(iv.sqrt(v1lo)-dk)**2;true1hi=(iv.sqrt(v1hi)+dk)**2
ral=true0lo/true1hi;rau=true0hi/true1lo
ans=dict(scope='actual original active stationary connected second-moment xi/L interval using original ν3 exact conditional partition bounds and Talagrand; not matched-scale or dynamic calibration',Z=[out(zl,sgn=-1),out(zu)],centered_zero_mean=[out(meanl,sgn=-1),out(meanu)],nu3_S0=[out(vl,sgn=-1),out(vu)],actual_S0=[out(true0lo,sgn=-1),out(true0hi)],actual_S1=[out(true1lo,sgn=-1),out(true1hi)],actual_ratio=[out(ral,sgn=-1),out(rau)],xi_over_L=[out(iv.sqrt(max(R(0),ral-1))/(2*iv.pi),sgn=-1),out(iv.sqrt(rau-1)/(2*iv.pi))],conditional_radial_fee=out(phi,30))
print(json.dumps(ans,indent=2));(here0/'active_baseline_xi.json').write_text(json.dumps(ans,indent=2)+'\n')
