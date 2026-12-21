"""Support of the joint cost ellipsoid. Inputs B and kappa are physical upper and lower bounds."""
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
costs={"base":F('6.117873145990e-6'),"affine":F('.000005680399225129')}
def rt(x):
    n=10**21
    q=math.isqrt(int(n*n*x))
    return F(q+int(q*q<n*n*x),n)
def fmt(x):
    n=10**21
    a=-(-x.numerator*n//x.denominator)
    return str(a//n)+'.'+str(a%n).zfill(21)
import json,sys,math
def line(a,b,u,v):
    # Bound sum_i sqrt(a_i + b_i t), t in [u,v]. Floats only select tangency.
    rows=[(x,y) for x,y in zip(a,b)if x or y]
    assert all(min(x+y*u,x+y*v)>=0 for x,y in rows)
    low=float(u);high=float(v)
    for _ in range(48):
        mid=(low+high)*.5
        deriv=sum(float(y)/math.sqrt(max(1e-60,float(x)+mid*float(y)))for x,y in rows)
        if deriv>0:low=mid
        else:high=mid
    t=max(u,min(v,F(str((low+high)*.5))))
    e=[max(F(1,10**21),rt(x+y*t))for x,y in rows]
    return max(sum((z+(x+y*end)/z)/2 for (x,y),z in zip(rows,e))for end in (u,v))
def support(L,R,B,kappa,C=F(),C1=F()):
    L,R,B,kappa,C,C1=[F(str(z))for z in (L,R,B,kappa,C,C1)]
    assert min(L,R,B,kappa,C,C1)>=0
    C1=min(C1,C)
    u=C1/C if C else F(1)
    a=[F(),R,B]
    b=[L,-R,-B*kappa/(1+kappa)]
    s=line(a+[C],b+[F()],F(),u)
    if u<1:s=max(s,line(a+[F(),C-C1],b+[C1,C1-C],u,F(1)))
    return s
def inputs(arm='A',affine=True):
    assert arm in ('A','B')
    j=json.loads((here/'checked.json').read_bytes())[arm+('_affine'if affine else '')]
    s='affine'if affine else 'base'
    C1=F(json.loads((here/'gate.json').read_bytes())['best'][s]['P2'])
    return F(j['linear']),F(j['higher']),costs[s],C1
def combined(B,kappa,arm='A',affine=True):
    """Upper norm (not squared) as Fraction. B bounds Gamma+kappa*linear_projection_squared."""
    L,R,C,C1=inputs(arm,affine)
    return support(L,R,B,kappa,C,C1)
def result():
    rows=[]
    def one(B,kappa):
        L,R,C,C1=inputs()
        old=rt(B)+rt(C)+rt(L+R)
        mid=rt(C)+support(L,R,B,kappa)
        new=combined(B,kappa)
        assert new<=old+F(1,10**17)
        return {k:fmt(v)for k,v in dict(B=B,kappa=kappa,naive=old,inherit_only=mid,norm=new,square=new**2).items()}
    for k in (0,1,3,5,10,25):
        for b in ('0','.00005','.00010','.00015','.00020'):rows.append(one(F(b),F(k)))
    return dict(conditional_examples=True,arm='A',affine=True,rows=rows)
if __name__=='__main__':
    data=result()
    for x in data['rows']:
        if F(x['kappa'])==5:print(x)
    path=here/'combined.json'
    if '--write'in sys.argv:
        with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(path.read_bytes())==data
