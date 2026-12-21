"""Independent Wick inverse of the power equation and generator-column check."""
from sharper import *
sys.path.insert(0,str(folder.parent/'density_phase_variance'))
from verify import adj,time_integrals
from math import comb
sys.path.insert(0,str(folder.parent/'cubic_control'))
import lift
@cache
def drift_column(H):
    col=lift.column(H)
    col[H]+=lift.rate(H)*(lift.B//500)
    return col
def audit(W,reference):
    coeff=Counter()
    for n,v in W.data.items():
        for r in product(*(range(j+1)for j in n)):
            q0=v*prod(comb(i,k)**2*fac(k)/b**k for i,k,b in zip(n,r,q))
            H=tuple(x for p,i,k in zip(axes,n,r)for x in (p,m.neg(p))*(i-k))
            coeff[lift.canon(lift.enc(H))]+=q0
    assert coeff.pop(b'')==W.gaussian()
    exact=Counter()
    for h0,v in coeff.items():
        amp=v*500/(lift.B*lift.rate(h0))
        for y,b in drift_column(h0).items():exact[y]+=amp*b
    shift=exact.pop(b'',R())
    mass=sum(ceil(10**42*b*b*lift.mul(y)*500**len(y)/(
        prod(lift.q[j]for j in y)*len({bytes(sorted(y.translate(op)))for op in lift.trans})))for y,b in exact.items())
    penalty=sig*root(R(mass,10**42))
    assert m.fmt(shift)==reference['shift']
    assert out(penalty)==reference['penalty']
    assert out(W.gaussian()+shift+penalty)==reference['corrected']
    print('Wick column check',len(coeff),len(exact),reference['corrected'])
def check():
    l=2*(beta-alpha)
    e1=(exp(2*alpha*h)[1]-exp(2*beta*h)[0])/l
    e0=(exp(2*alpha*h)[0]-exp(2*beta*h)[1])/l
    data=json.loads((folder/'power.json').read_bytes())
    w=J(2*alpha)*g+((J(2*beta)-e0)*C.gaussian()+e1*C)*H
    for row,tag in [(w,'weighted'),(g,'P'),(H,'H'),(V*C,'VC')]:audit(row,data[tag])
    # Independent 32-term expansion of the two integrated exponentials.
    for b in (alpha,beta):
        def exact(y):return sum((-y)**j*h**(j+1)/fac(j+1)for j in range(33))
        x=(1-exact(l+b)/exact(l))/(b*exact(b))
        assert 0<weight(b)-x<R(1,10**16)
    time_integrals()
    adj((0,1,2,3))
if __name__=='__main__':check()
