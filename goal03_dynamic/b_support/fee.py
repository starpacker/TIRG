"""Price the original B edge using two stationary support planes, no physical draws."""
import sys,json
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
from math import factorial
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.edge_review.check import rt,out,atan
assert __debug__
def read(tag):return json.loads((here.parent/(tag+'.json')).read_bytes())
K=[9,18,45]
I=range(3)
n=[6,12,24]
h=F(1,250)
D=list(map(F,['.00105006','.00125120','.00355730']))
X=list(map(F,['.010521','.079245','.155744']))
w=list(map(F,['.115','.195','.92']))
tau=F(read('local_residual/paired')['norm_upper'])
V=F(read('channel/rescale')['full']['upper'])
shell=[F(read('vis_flow/visible')['shell'][str(k)]['upper']) for k in K]
def terms():
    pi=F('3.14159265358979323')
    assert 16*atan(5,26)-4*atan(239,7)>pi
    # e >= exp(.162)-1, eps_i >= 1-1/sinhc(beta_i)
    m=81*h/2
    e=sum(m**k/factorial(k) for k in range(1,13))+2*m**13/factorial(13)
    eps=[]
    for k in K:
        x=h*abs(81-2*(k+3))/2
        assert 0<x<1
        sh=sum(x**(2*j)/factorial(2*j+1) for j in range(6))+2*x**12/factorial(13)
        eps.append(1-1/sh)
    info=read('paired_caps/narrow')
    def vel(i,p):
        return rt(F(info['flow'][str(p)])/((1+F(info['cn'])*K[i])*n[i]*2**(p//2-1)),p)
    for i,j in combinations(I,2):
        k=3-i-j
        d=w[j]-w[i]
        b=d*(e/6+eps[j]/2)+w[i]*(1+e)*eps[i]/2
        def jump(p):
            return rt(8 if p==4 else 48,p)*rt(h)*(F(4,15)+4*e/35)+h*vel(k,p)*(F(1,6)+e/12)
        # Exponents in units of 1/24. Variables are force and field moments,
        # and *whole* shell energies of the true stationary current.
        yield 'DD',2*h*(d/pi+b),{i:9,j:9,k+3:3}
        yield 'DX',2*h*w[i]*jump(4),{i:9,j:9}
        for a,l in ((i,j),(j,i)):
            yield 'V',2*h*(d/2+b)*rt(F(1,n[a])),{a+6:12,l:9,k+3:3}
            yield 'VX',2*h*w[i]*jump(6)*rt(vel(a,4)**2/F(n[a])**5,12),{a+6:10,l:9}

def angle(k,r,c):
    # v=U+E, E.U=-||E||^2. Complete squares in each real shell.
    assert k>max(c) and min(c)>=0
    return (k-2*r if k>=2*r else F())*tau*tau+r*r*V/k+sum(
            (k-r)**2*a*s/(k*(k-a)) for a,s in zip(c,shell))
def fee(params):
    slopes=[F() for _ in range(9)]
    intercept=F()
    t=list(map(F,params['point']))
    assert len(t)==9 and min(t)>0
    by={}
    for label,c,p in terms():
        assert sum(p.values())<=24
        value=F(1)
        for i,q in p.items():value*=t[i]**q
        v=c*rt(value,24)
        by[label]=by.get(label,F())+v
        for i,q in p.items():slopes[i]+=v*q/(24*t[i])
        intercept+=v*(24-sum(p.values()))/24
    assert sum(by.values())==intercept+sum(a*b for a,b in zip(slopes,t))
    a=F(params['a'])
    assert F(1,4)<=a<=1 and all(v<=a*d for v,d in zip(slopes[:3],D))
    B=list(map(F,['.530361','.403147','.264882']))
    # Certified by modes.py, using the same physical boundary law.
    assert read('b_support/modes')['upper8']==list(map(str,B))
    field=sum(max(F(0),c-a*x)*b**8 for c,x,b in zip(slopes[3:6],X,B))
    pressure=angle(F(params['k']),F(params['r']),slopes[6:])
    return dict(a=str(a),support=[out(v) for v in slopes],at_point={k:out(x) for k,x in by.items()},
          intercept=out(intercept),field=out(field),flow=out(pressure),fee=out(intercept+field+pressure))
if __name__=='__main__':
    print(json.dumps({k:fee(x) for k,x in read('b_support/anchors').items()},indent=1))
