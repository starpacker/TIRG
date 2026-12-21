"""Independent secants and direct product checks for the power-tail certificate."""
from fractions import Fraction as F
from hashlib import sha256
from math import ceil
from pathlib import Path
import json
import numpy as np

assert __debug__
here=Path(__file__).resolve().parent
def read(k):
    return json.loads((here.parent/(k+'.json')).read_bytes())
record=read('power_tail/checked')
old=read('static_tail/checked')
a,bp,br,ymax,p=(F(record[k]) for k in ('a','bp','br','ymax','power'))
assert p==F(3,2) and 0<a<1 and min(bp,br,ymax)>0

def product():
    # For X=min(S,358), write L=-sum(log(1-X/359)).
    # E exp(-p L) = (1-p E[(359/p)(1-(1-X/359)^p)]/359)^n.
    # At a fixed law all bad events exp(-p L)>exp(7) E exp(-p L)
    # are left half-lines of the SAME L, including the original p=1.
    # Numerical protection gives L <= L_J. No conditioning on that protection.
    hashes=read('../goal03_sigma/static/receipt')['source_sha256']
    den=359*2**52
    n=peak=s1=s2=s3=0
    for j in range(32):
        path=here.parents[1]/'goal03r16'/'raw'/f'part{j:02d}.npz'
        assert sha256(path.read_bytes()).hexdigest()==hashes[path.relative_to(here.parents[1]).as_posix()]
        with np.load(path,allow_pickle=False) as f:
            y=f['y'][:,0]
            assert len(y)==10000 and 0<=y.min()<=y.max()<1
            for t in y:
                z=ceil(t*2**52)
                peak=max(peak,z)
                s1+=z
                s2+=z*z
                s3+=z*z*z
            n+=len(y)
    assert n==old['n']==320000 and 0<peak<den
    # Use only the first two powers and a geometric bound on the tail.
    upper=F(s1,den)+F(s2,2*den**2)+F(s3,3*den**2*(den-peak))
    price=359*(upper+7/p)/n
    assert price<=F(record['product'])
    return price

def secants():
    # s=359(2t-t^2) maximizes t*s-359(t^2-t^3/3) as a function of t
    # for the corresponding s. Above 358 the t=1 line is short by 1/(p sqrt(359)).
    # Check endpoint margins by a secant test on the cubic in d=t-a.
    a0=359*a*a*(1-a/3)
    a2=359*(1-a)-1/(4*bp)
    B=151*F('.96')/F('1.6')
    end=a
    margins=[]
    for row in read('power_tail/params'):
        l,u,e,k=map(F,row)
        assert end==l<u<=1 and 0<e<=F('.16') and k>0
        end=u
        c=F('.24')+(F('.16')-e)*F('2.974')
        # Upper square y b^2 + r R^4 - (b+R^2/(4e))^2/(4c)
        # has a positive diagonal and zero determinant.
        y=(1+k)/(4*c)
        r=y/(k*(4*e)**2)
        assert y<=ymax and y>1/(4*c)
        assert (y-1/(4*c))*(r-1/(4*c*(4*e)**2))==1/(16*e*c)**2
        # Max d x - bp x² and d r z² - br z³ at x=d/(2 bp), z=2 d r/(3 br).
        a1=359*a*(2-a)-B*y
        h=2*r/(3*br)
        a3=-F(359,3)-h*h*(r-br*h)
        def f(d):return a0+d*(a1+d*(a2+d*a3))
        x,z=l-a,u-a
        # f(d) - chord(d) = (d-x)(d-z)(a2+a3(d+x+z)).
        assert a3<0 and a2+a3*(2*x+z)<=0
        margins.extend((f(x),f(z)))
    assert end==1 and 2*record['cells']==len(margins)
    assert margins[-1]>0 and margins[-1]**2*359*p**2>1
    low=F(record['smallest_control'])
    assert 0<low<=min(margins)<low+F(1,10**24)
    return min(margins)

def run():
    price=product()
    gap=secants()
    # For t<a the conjugate after subtracting a S is nonpositive.
    # Otherwise (t-a)/(1-a)<=1, so no additional 1/(1-a) on either excess.
    P=F(old['same_statistic_inversion']['p4'])/F('.96')**2
    charge=bp*P+br*F('.000832')
    extra=ymax*F(3,5)*F(old['tails']['Y'])+F(old['tails']['D'])
    assert charge<=F(record['moment_price']) and extra<=F(record['overshoot'])
    c=F(old['cap_interval'][1])
    bound=359*(c/(359-c)-F(7,3*old['n']))
    assert price<=bound<=F(record['product'])<bound+F(1,10**24)
    S=(bound+charge)/(1-a)+extra
    T=F('.00165')*(S-F(old['threshold']))
    K=-F('.72')*T
    eps=F(2,10**24)
    assert S<=F(record['S_upper'])<S+eps
    assert T<=F(record['T_upper'])<T+eps
    assert 0<F(record['K00_lower'])<=K<F(record['K00_lower'])+eps
    return dict(cells=record['cells'],min_secant=str(gap),
                product_upper_units_1e24=ceil(price*10**24),K00_lower=record['K00_lower'])

if __name__=='__main__':print(json.dumps(run(),indent=1))
