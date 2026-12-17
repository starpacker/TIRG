"""Price A and the JS term for B from the two certified RMS residuals.

Usage: python -B quote.py EVEN ODD [kappa]
The residuals are T4, before transfer, in 1e-9 RMS units. For exact
fractions call quote(even,odd,kappa) in the same units. The third
argument is the original B sign information upper bound in nats.
"""
from direction import R,F,rr,iv,here,prices,verify_inputs,line,sharp,fee
import sys
# Deterministic enclosures. Check independently with flow.py,
# direction.py full and transport.py.
transport=[
    # base cap, S, 1e6*C
    (31,63465,1312),
    (35,65557,869),
    (39,67738,641),
    (43,70012,495),
    (47,72383,390),
    (51,74857,312),
    (55,77438,256),
    (59,80131,210),
    (63,82941,174),
    (67,85875,145)]
def static():
    # Independent replay of every aggregate integer transformation.
    import numpy as np
    verify_inputs()
    with np.load(here/'prior.npz') as x:
        assert np.array_equal(x['j'],np.arange(256))
        assert x['lower'].shape==(256,4)
        assert len(set(x['sha']))==256 and all(len(s)==64 for s in x['sha'])
        sums=[sum(map(int,col)) for col in x['lower'].T]
        print('log lattice sums',sums)
    out=[]
    for v in sums:
        assert v<0
        m=(F('9.22')-F(v,2**44))*62/F('.95')/2**24
        out.append(m/F('1.273')+F('2.559')**10*9**9/(10**10*8**9))
    print('static upper',list(map(float,out)))
    return out
def residual(even,odd):
    e,o=rr(even),rr(odd)
    assert e>=0 and o>=0
    # Trial-to-TRUE-K transfer. A small upward rounding is used for each parity.
    return (R(8)*iv.sqrt((e+495)**2+(o+955)**2)*R('1e-9')).b
def transfer(tau,r):
    best=None
    for key,s,h in transport:
        S=R(s)/1000;C=R(h)/10**6
        # t+=mass of positive part of displaced mean density.
        # Cost per L1 in the middle branch is below 3.31.
        quad=tau*r*r*S
        for k in range(20,61):
            g=R(k)/4
            tail=tau*4*8**8/10**10*R('2.559')**10/g**8
            tv=(2*tau*g+R('3.31'))*C*r
            cost=(quad+tail+tv).b
            if best is None or cost<best[0]:best=(cost,key,g,quad.b,tail.b,tv.b)
    return best
def quote(even,odd,kappa=None,rows=None):
    return _quote(even,odd,kappa,rows,R('.000430'))
def _quote(even,odd,kappa,rows,dynamic):
    if rows is None:rows=static()
    assert len(rows)==4 and all(v>=0 for v in rows)
    r=residual(even,odd)
    print('T4 RMS, even odd, 1e-9 units',float(F(even)),float(F(odd)))
    print('true K residual l2',r)
    results=[]
    for (tau,L,T,_,M),(w,C),value in zip(prices(),sharp(),rows):
        cost,key,g,quad,tail,tv=transfer(tau,r)
        a=1/(1-iv.exp(-L))
        x=rr(value)+dynamic+cost
        d=a*x
        I=C*d+fee(w)
        js=M*d
        print('L,cap base,g,quad,tail,tv,Dv,I_A,JS_even',
            *map(float,(L.b,key,g.b,quad,tail,tv,d.b,I.b,js.b)))
        results.append((I.b,js.b,d.b))
    A,J,D=map(min,zip(*results))
    print('A upper',A)
    print('B JS contribution',J)
    if kappa is None:return A,J,D
    k=rr(kappa)
    assert k>=0
    B=line(k+J)
    print('B upper, using external kappa',k.b,B)
    return A,J,D,B
if __name__=='__main__':
    assert len(sys.argv) in (3,4)
    print('Conditional on supplied RMS inputs, upstream events and arithmetic.')
    quote(*sys.argv[1:])
