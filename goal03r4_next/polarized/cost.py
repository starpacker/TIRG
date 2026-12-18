"""Finite sufficient call counts for the conditional integral. No trajectory generator."""
from tilt import *
from fractions import Fraction as F
from decimal import Decimal as D
import json
def load():
    r=json.loads((Path(__file__).resolve().parents[1]/'fourth_bounds.json').read_text('utf8'))
    return {k:R(x['I'][0]) for k,x in r['joint']['channels'].items()}
def rare(n):
    # transfer positive part at level exp(100), for the true law
    p=iv.exp(-R(791)/10)+iv.exp(-R(49)**2/32)
    h=2*iv.exp(-price(8,1))+iv.exp(-R(35)**2/32)
    h+=iv.exp(-(iv.sqrt(-iv.log(p))-iv.sqrt(R(8)))**2)
    assert p<iv.exp(-R(8))
    n=R(n)
    assert n<=iv.exp(110)
    b=iv.exp(-n*iv.exp(-101))+2*h/(1-iv.exp(-1))+(2*n-1)*R('1.1e-72')
    print('true-log-tail per half, F_n upper, 124*F_n',*[float(x.b) for x in (h,b,124*b)])
    return b
def u(q):
    # upward integer. .b conversion through mpf, never through binary64
    x=int(q.b)+1
    if not R(x)>q:
        x=int((q.b*(1+R('1e-30'))).b)+1
    assert R(x)>q
    return x
def text(x):
    return format(D(int(x)),'.5E')
def counts(M,loss,m,n,low,tail=None):
    # Each independent replication uses one base + m dyadic levels.
    # Both endpoint weights, same success path.
    V=R(240)**2+R(253)**2*n*M
    C=R(260)*n
    assert iv.log(R(n))<110 and 2+iv.log(R(n))+124<240
    work=n*(2+3*m)//2
    B=81
    assert 2*iv.exp(-R(B)/8)<R('.000081')
    for W in ('10','3','1','.38'):
        # Total *full* width per arm available by intersection with existing
        # lower bounds. Anchor is old certified endpoint, not a new KL value.
        width=low*(iv.exp(R(W)/3)-1)
        fixed=2*C*loss+R('1.81e-16')
        e=width/8
        residual=width-fixed-4*e
        assert residual>0
        if tail is not None:assert residual>124*tail
        copies=u(16*V/e**2)
        rows=B*8*work*copies
        print('W, arm width, allowed F_n, M_batch, hard cap',W,
              format(float(width.a),'.5g'),format(float((residual/124).a),'.5g'),
              text(copies),text(rows))
def heavy():
    n=2**152
    b=rare(n)
    for arm,low in load().items():
        M,loss=bound(arm,300,1000,62,2048)
        counts(M,loss,2048,n,low,b)
def light():
    for arm,low in load().items():
        s=R(1) if arm=='A' else R('.8')
        M,where=quote(arm,8,82,18,s)
        assert M<(R('8.17e22') if arm=='A' else R('8.62e21'))
        p=16*iv.exp(R('2.172')-82)
        loss=R('1.1e-72')+iv.exp(-price(8,1))+iv.exp(-(iv.sqrt(-iv.log(p))-iv.sqrt(R(8)))**2)+M/(4*2**156)
        print('light',arm,float(M.b),where,float(loss.b))
        counts(M,loss,156,12,low)
if __name__=='__main__':
    assert __debug__
    light()
    heavy()
