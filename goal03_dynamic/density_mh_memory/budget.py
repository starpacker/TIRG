"""Conditional sufficient budgets. None of the three target norms are certified here."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from math import factorial
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_mh_observed'))
from power import fmt,root,exp1
def cosh(v):
    assert 0<=v<=1
    return sum(v**i/factorial(i)for i in range(0,22,2))+2*v**22/factorial(22)
def sinh(v):
    assert 0<=v<=1
    return sum(v**i/factorial(i)for i in range(1,22,2))+2*v**23/factorial(23)
def result():
    p=here.parent.parent/'goal03r4_next'
    I=F(json.loads((p/'fifth_bounds.json').read_bytes())['joint']['channels']['A']['I'][1])
    u=F('.55')/4
    mu=F('.113344')/4
    sig=8*F('.000982446')
    assert sig**2>=64*4*F('.0000002413')
    E=cosh(u)-1
    O=sinh(u)
    a,b,c=O*mu/u,O*sig/u,sig*exp1(u)*root(cosh(4*u)-1)/2
    penalty=F('.00004552300')
    factor=2*exp1(F('.094'))
    def payment(Q,H,K):
        # Q=E||q||^2, H=E||h||^2, K=|| ||h||^2 ||_{2,pi}
        if H*H*(a*a+b*b)<=a*a*K*K:
            avg=a*H+b*root(K*K-H*H)+c*K
        else:avg=K*(root(a*a+b*b)+c)
        avg=min(avg,O*H)
        d2=(Q+(root(Q*E)+root(avg))**2)/2
        naive=(Q+(root(Q*E)+root(O*H))**2)/2
        return {'Q':fmt(Q),'H':fmt(H),'K':fmt(K),'unweighted':fmt(root(naive)),'E_HRo':fmt(avg),
                'direction_norm':fmt(root(d2)),'A_KL':fmt(penalty+factor*d2),
                'A_KL_unweighted':fmt(penalty+factor*naive),'factor':fmt(I/(penalty+factor*d2),False)}
    rows={str(j):payment(j*F('.000053'),j*F('.00222'),j*F('.00278'))for j in (1,2,4,8,10,12,16)}
    return dict(conditional_only=True,inputs={k:fmt(v)for k,v in dict(previous=I,u=u,mu=mu,sigma=sig,E=E,O=O,a=a,b=b,c=c,factor=factor,fee=penalty).items()},
           sufficient_d_norm={str(k):fmt(root((I/k-penalty)/factor,False),False)for k in (1,2,5,10,20)},rows=rows)
if __name__=='__main__':
    data=result()
    print(json.dumps(data,indent=1))
    out=here/'budgets.json'
    if '--write'in sys.argv:
        with out.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(out.read_bytes())==data
