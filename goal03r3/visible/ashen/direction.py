"""Camera tests under the capped activation shift. No sampling.
Independent of the statistic; immutable inputs are verified by their hashes.
"""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from mpmath import iv
import json,sys
iv.dps=40
R=iv.mpf
here=Path(__file__).resolve().parent
def rr(x):
    t=F(x)
    return R(t.numerator)/t.denominator
def prices():
    # Static statistic columns, order and parameters as in freeze.md.
    return [[R(v) for v in row.split()] for row in (
        '1.39 1.07 1.60 3.620 .746',
        '1.45 1.15 1.64 3.624 .761',
        '1.60 1.37 1.74 3.638 .799',
        '1.50 1.29 1.68 3.641 .786')]
def sharp():
    # Same two occupancy costs as the baseline, with deterministic L-specific weights.
    return [tuple(map(R,row.split())) for row in (
        '.72 3.216','.69 3.271','.60 3.415','.63 3.364')]
def fee(w):return w*R('.00037660')+(1-w)*R('.00001324')
def verify_inputs():
    for row in (here/'freeze.sha256').read_text('utf-8-sig').splitlines():
        sha,path=row.split()
        assert sha256((here/path).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==sha,path
    print('frozen static sources verified')
def cosh(t):return (iv.exp(t)+iv.exp(-t))/2
def phi(t):return t-1+iv.exp(-t) if t>0 else R(0)
def verify_ratio():
    r=R('.58')
    fp=(R('.007')+2*R('.034')/R('.6'))*2/R('.6')**2
    assert 1+2*fp/r<R('3.31')
    w,u,z=map(R,('.438413','1.559972','3.041501'))
    for (tau,L,T,C,M),(ws,Cs) in zip(prices(),sharp()):
        lam=1/(iv.exp(L)-1)
        assert lam<R('.53') and cosh(T)<3
        assert 3*lam<2 and 3*lam+(3*lam)**2<5
        def v(t):
            x=lam*cosh(t)
            return iv.sqrt(1+2*lam+x*x)-x
        def g(t):
            if t<=T:
                x=lam*cosh(t)
                return 1+2*lam/(1+x+iv.sqrt(1+2*lam+x*x))
            return 1+(1-v(T))/(cosh(t)-1)
        # The last small-e cell covers C0(.58)+f(1) before the (v-.58)+ penalty.
        lo=R('.578')
        a=1+lam
        d=((-v(T)*iv.sqrt(lo)+iv.sqrt(v(T)**2*lo+4*lam*a))/(2*lam))**2
        assert d>r
        assert 2*iv.log(1+v(T)*iv.exp(-L/2)*iv.sqrt(r)/lam)>r*(1-iv.exp(-L))
        assert -iv.log(d)+2*iv.log(a/(lam+v(T)*iv.sqrt(lo/d)))+(d-lo)*lam/a>-iv.log(r)
        # A. Small y via y coth(y/4), large y via an elementary tail inequality.
        assert C*g(R('.5'))>(iv.exp(R('.5'))+1)/(iv.exp(R('.5'))-1)
        assert C*(1-iv.exp(-5))**2>1+w*u+(1-w)*z
        assert Cs*g(R('.5'))>(iv.exp(R('.5'))+1)/(iv.exp(R('.5'))-1)
        assert Cs*(1-iv.exp(-5))**2>1+ws*u+(1-ws)*z
        assert round(float((400*T).b)) in (640,656,696,672)
        margin=R(100)
        margin_s=R(100)
        for i in range(200,2001):
            y=R(i)/200
            q=iv.exp(-y/2)
            d=1+q*q-2*q*v(min(y/2,T))
            gap=C*d+w*phi(y-u)+(1-w)*phi(y-z)-y*(1-q*q)
            margin=min(margin,gap.a)
            gap_s=Cs*d+ws*phi(y-u)+(1-ws)*phi(y-z)-y*(1-q*q)
            margin_s=min(margin_s,gap_s.a)
        assert min(margin,margin_s)>R(50)/(8*200**2)
        print('new A weight, C, fee and margin',ws.b,Cs.b,fee(ws).b,margin_s)
        # B. phi_B/D decreases, while D_v/D=g decreases, so use opposite endpoints.
        bound=R(0)
        for i in range(1200):
            t=R(i)/200
            b=t+R(1)/200
            e=iv.exp(t)
            c=cosh(t)
            ratio=(t*(e-1/e)/2-c*iv.log(c))/(c-1) if i else R(1)
            bound=max(bound,(ratio/g(b)).b)
        assert bound<M and iv.log(2)/(1-1/cosh(6))<M
        print('lambda, gap A, bound B',float(lam.b),float(margin),float(bound))
def line(k):
    """JS upper k on the fixed B movie. Return the label JS-tail KL price."""
    lines=json.loads((here.parents[1]/'label/report.json').read_text())['js_lines']
    best=R('+inf')
    for i,(m,b) in lines.items():
        x=R(int(i))/100
        q=iv.exp(-x)
        y=x*(1-q)/((1+q)*iv.log(2/(1+q))-x*q)
        if y<R(m):best=min(best,(R(m)*k+R(b)).b)
    assert best<R('+inf')
    return best
def verify_occupancy():
    sys.path.insert(0,str(here.parent))
    import occupancy as o
    w,u,v=map(R,('.438413','1.559972','3.041501'))
    total=R(0)
    for q,x,b,h,t,i in [(w,u,'.2425','.1032','.2305',930),(1-w,v,'.3456','.1756','.3456',4675)]:
        k=x-R(b)
        f=o.front(k,F(t))
        g=o.back(k,F(b),R(h),i)
        each=(1+R(h))*f+g
        print('separate occupancy',i,each.b)
        assert each<R('.00037660' if i==930 else '.00001324')
        total+=q*each
    print('occupancy total',total.b)
    assert total<R('.00017254')
if __name__=='__main__':
    verify_inputs()
    verify_ratio()
    if len(sys.argv)>1:
        assert sys.argv[1:]==['full']
        verify_occupancy()
