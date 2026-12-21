"""One-dimensional exact positive-part costs for hidden scores."""
from fractions import Fraction as F
from math import prod,ceil,isqrt,factorial
from pathlib import Path
import sys,json
root=Path(__file__).resolve().parent
def load(p):return json.loads((root.parent/(p+'.json')).read_bytes())
def fmt(x):
    s=10**23
    i=ceil(x*s)
    return f'{i//s}.{i%s:023d}'
def sq(x):
    s=10**35
    t=isqrt(int(s*s*x))
    return F(t+int(t*t<x*s*s),s)
def price(cam):
    par=load('density_hidden_stein/'+cam)
    t=load('density_prefix/tail')
    tau2=F(t['tau2']);sigma=F(t['sigma'])
    u=F(par['rms']);l4=F(par['test4_sq'])
    L=[F(z)for z in par['L'].values()]
    assert par['center']=='1/2' and '(0, 0, 0)' not in par['L']
    answers=[]
    for num in (90,95,97,98):
        lam=F(num,100)/max(L)
        m=prod(1/(1-y*lam) for y in L)
        s=10**35
        m=F(ceil(m*s),s)
        for a in range(10,96):
            b=a/lam
            # x^j <= (j/lambda)^j exp(lambda*x-j), j=2,4.
            def tail(j):
                E=sum(F((a+j)**i,factorial(i))for i in range(160))
                return F(ceil(m*(j/lam)**j*s/E),s)
            v=F(fmt(sq(tail(2)+sigma*sq(tail(4)))))
            def valid(w):
                return w>u and (w*w-u*w)**2>=tau2*(b*w*w+l4*v)
            lo=0;hi=10**22
            assert valid(F(hi,10**22))
            while hi>lo+1:
                mid=(lo+hi)//2
                if valid(F(mid,10**22)):hi=mid
                else:lo=mid
            w=F(hi,10**22)
            answers.append((w,num,a,b,v))
    w,num,a,b,v=min(answers)
    return dict(camera=cam,slope_percent=num,cut=a,b=fmt(b),tail2_norm=fmt(v),explicit=fmt(u),
        rough=fmt(w-u),nonJ_rms=fmt(w),old_projection_sqrt=fmt(sq(F(load('density_visible_sector/checked')[cam]['projected_U']))))
if __name__=='__main__':
    z={c:price(c)for c in 'AB'}
    print(json.dumps(z,indent=1))
    if (root/'checked.json').is_file():assert z==load('density_hidden_stein/checked')
