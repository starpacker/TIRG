"""Read the original five-direction data and check the scalar 6..10 dual directly."""
from fractions import Fraction as Q
from math import factorial as fac,isqrt,comb
from pathlib import Path
import json,sys
assert __debug__
here=Path(__file__).resolve().parent
def read(name):
    return json.loads((here.parent/(name+'.json')).read_bytes(),parse_float=lambda s:Q(float(s)))
def upper(x,prec=22):
    n=-((-x*10**prec)//1)
    return ('-'if n<0 else '')+str(abs(n)//10**prec)+'.'+str(abs(n)%10**prec).zfill(prec)
def lower(x):
    s=upper(-x)
    return s[1:]if s.startswith('-')else '-'+s
def root(x):
    assert x>=0
    r=isqrt(x.numerator*10**72//x.denominator)
    return Q(r+(r*r*x.denominator!=x.numerator*10**72),10**36)
def quadratic(a,K):
    return sum(x*y*Q(e)for x,row in zip(a,K)for y,e in zip(a,row))
def verify_dual(caps,params):
    b=read('density_compensate/energy')
    k=Q(b['b'])/144
    ell=1-Q(b['eta'])-k
    alpha=ell/k
    assert ell>0
    a=[Q(1)]+[Q(x,10**10)for x in params]
    src=read('density_extra_freq/forms')
    direct=quadratic(a,src['matrix'])
    c=read('density_fenchel/correction')
    exact=read('density_high/exact')
    floor=Q(1,4096)-Q(exact['row_max'],exact['denominator'])
    assert floor>Q(1,8192)
    inv0=quadratic(a,c['matrix'])/c['grid']
    correction=sum(abs(x)*Q(y)for x,y in zip(a,c['residuals']))
    inverse=(root(inv0)+root(correction**2/floor))**2
    base=direct+inverse
    assert base>0
    H=read('density_adjoint4/fixed')['hist']
    N={i:Q(x)for i,x in enumerate(caps,6)}
    assert set(N)==set(range(6,11))
    powers={}
    for n in N:
        terms=Q()
        for j,_,v in H.get(str(n),[]):
            L=n*Q(1487,500)+9*j
            assert L!=144 and v>=0
            if L>144:
                y=(1+a[3])*L/(L*(1+alpha)-144)
            else:
                y=a[2]/alpha
            terms+=Q(v,10**24)*y*y/L
        powers[n]=terms
    S=sum(y*y for y in N.values())
    # Pick one nonzero multiplier, do not assume exact attainment of the minimum.
    scale=10**14
    tau=Q((root(alpha*base/S)*scale)//1,scale)
    assert tau>0
    # Independently split off a rational share of ell H for each unknown rank.
    extra=Q();splits=[]
    for n,w in N.items():
        p=powers[n]
        delta=alpha if not p else Q((tau*w*alpha*scale)//(tau*w+alpha*root(p)),scale)
        assert 0<delta<=alpha
        splits.append(str(delta))
        if p:
            assert delta<alpha
            extra+=p*alpha*delta/(alpha-delta)
        extra+=tau*tau*w*w/delta
    fee=(base+extra)/(4*k*tau)
    common=root(base*S/alpha)/(2*k)
    adj=sum(N[n]*root(powers[n])for n in N)/(2*k)
    assert abs(fee-common-adj)<Q('1e-23')
    return fee,dict(caps=list(caps),parameters=params,direct=upper(direct),inverse=upper(inverse),
                    joint_norm=upper(root(S)),common=upper(common),cross=upper(adj),
                    lambda_trial=str(tau),reserves=splits,certified=upper(fee))

def envelope(v):
    out=[Q()for _ in range(11)]
    for i,w in enumerate(v):
        for j,b in enumerate((8,10,2,2)):
            for l in range(min(i,j)+1):
                k=i+j-2*l
                # m! n! k!/(l!(m-l)!(n-l)!)^2 is the squared contraction factor.
                sq=Q(fac(i)*fac(j)*fac(k),(fac(l)*fac(i-l)*fac(j-l))**2)
                out[k]+=w*b*root(sq)
    return out

def assemble():
    saved=read('density_full_drift/enclosed')
    rates=read('density_full_mark/raised')['rows']
    low=read('density_full_drift/exact_low')
    pair=read('density_full_drift/lateral')['pair_squares']
    check=read('density_full_drift/check')
    slot=read('density_slot_error/checked')['bounds']['rounded_sum']
    v=envelope([1,2,4,15,16,17,8,12])
    w=envelope([0,0,0,Q(low['gradients'][3]),Q(low['gradients'][4])])
    pp=Q(1,10**6);guard=Q(1,10**7)
    billed=lambda x:root(x/(1-pp))
    rho=Q(read('density_outer/combined')['normalization']['energy'])
    Z=1+Q(read('density_mark_center/mass_checked')['sigma2'])
    outer=guard*v[0]+root(Z)*Q(slot['scalar'])
    outer+=root(rho)*(Q(low['negative'])+guard*root(sum(x*x/(i*Q('2.974')) for i,x in enumerate(v[1:6],1))))
    assert 0<=Q(saved['low_fee'])-outer<Q('1e-19')
    high=[billed(check[str(k)]['neg2'][4])+guard*(v[k]+w[k])for k in (6,7)]
    for k in range(8,11):
        y=[rates[k-j-3][0][j-1]for j in (2,3)if k-j<=7 and not(k==8 and j==2)]
        if k==8:y+=pair[3:5]
        high.append(sum(map(billed,y))+guard*len(y)*v[k])
    caps=['1.1815','.623','2.943','1.571','1.393']
    assert all(y<=Q(x)<=Q(z) and Q(x)-y<Q('1e-18')for y,x,z in zip(high,saved['high'],caps))
    pars=[-6155729620,-562920336,-1333546894,1201710164]
    top,receipt=verify_dual(caps,pars)
    assert abs(Q(saved['dual']['total'])-top)<Q('1e-17')
    left,right=map(Q,low['constant'])
    assert Q(saved['interval'][0])<=left-outer-top and right+outer+top<=Q(saved['interval'][1])
    tight=[upper(y,12)for y in high]
    best,alternative=verify_dual(tight,pars)
    return dict(low=upper(outer),high=tight,dual=receipt,
                total=upper(outer+top),interval=[lower(left-outer-top),upper(right+outer+top)],
                tighter=alternative,narrower=[lower(left-outer-best),upper(right+outer+best)])
if __name__=='__main__':
    ret=assemble()
    print(json.dumps(ret,indent=1))
    dest=here/'dual.json'
    if '--write'in sys.argv:
        with dest.open('x',encoding='ascii')as f:
            json.dump(ret,f,indent=1);f.write('\n')
    elif dest.exists():assert json.loads(dest.read_bytes())==ret
