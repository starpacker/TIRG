"""Tail and scalar dual inequality from displayed numbers at fixed trial values."""
import json,gzip
from pathlib import Path
from math import prod,factorial as fact
from fractions import Fraction as F
base=Path(__file__).resolve().parent
def load(n):return json.loads((base.parent/(n+'.json')).read_bytes())
sig=F(load('density_prefix/tail')['sigma'])
def upper(z,m=2):
    s=10**44;u=z*s**m
    i=0;j=1<<((int(u).bit_length()+m-1)//m)
    while i+1<j:
        k=(i+j)//2
        if k**m>=u:j=k
        else:i=k
    return F(j,s)
def rows(dual):
    for k in ('9','18','45'):
        with gzip.open(base/(dual+k+'.json.gz'),'rt')as f:yield json.load(f)
def sqr(r):
    u=F(r['base']['g2']);v=F(r['base']['g4'])
    assert v>u*u*(1+sig*sig)
    return u+sig*upper(v-u*u)
def exp_inv(x):
    r=F(1)
    for j in range(260,0,-1):r=1+x*r/j
    return 1/r
def physical(weights,n):
    return upper(2*sum(upper(F(z[str(n)])+sig*upper(F(z[str(2*n)])),n)**2 for z in weights))
def check():
    src={i:F(t) for i,t in load('density_lag_lift/checked').items()}
    Y=list(rows(''));B=list(rows('dual'))
    for h,z in zip(Y,B):
        assert [t[0]for t in h['bins']]==[t[0]for t in z['bins']]
        for tbl in [h,z]:
            for d,(c,w)in enumerate(tbl['bins'],1):
                assert len(w)==d+1
                from math import comb
                assert len({F(sum(u for _,u in r),comb(d,l))for l,r in enumerate(w)})==1
    D=load('density_gradient_cost/checked')
    P4=F(load('density_hodge_second/checked')['P']['L4'])
    N=[r['N']['moments']for r in Y]
    G=[r['G']['moments']for r in D.values()]
    N4=upper(2*sum(F(r['N']['L4'])**2 for r in Y))
    GP4=upper(2*sum(F(r['P']['L4'])**2 for r in D.values()))
    tau=F(load('density_hodge_product/checked')['Q'])
    history=load('density_history_shell/joint')['norm']
    z=F(history['Z']);a=(z+F(history['Q2']))/2
    # Simpler outward constants suffice for the witness of strict inequality.
    v=F('0.115465262915794')
    X4=F(load('density_static_lift/checked')['A']['X4'])
    assert v>X4+F(history['K8'])*F(history['P8'])*upper(F(1,2))
    W=F(load('density_odd_center/lag')['1']['W4'])
    N6,N12=physical(N,6),physical(N,12)
    G10=physical(G,10)
    cost=F(load('density_odd_motion/checked')['full']['total'])+F(1,10**13)
    cost+=upper(2*sum(map(sqr,Y)))+P4*N4
    u=F('11.974')/250
    # 20 terms positive geometric tail gives a lower bound on exp(-u).
    y=sum(u**j/fact(j)for j in range(20))
    lo=1/(y+u**20/fact(20)/(1-u/21))
    beta=(1-lo)/u;area=(u-1+1/y)/(250*u*u)
    cost+=area*(upper(2*sum(map(sqr,B)))+2*P4*GP4)
    cost+=N6*upper(tau*tau*v**4,6)/2+area*G10*upper(tau**6*v**4,10)/2
    assert cost<src['first']+F(1,10**15)
    # Exponential tilt with the widest coordinate explicitly isolated.
    D=list(map(F,load('density_odd_center/lag1')['L'].values()))
    r=F(97,100)/max(D);j=round(src['M_clip']*r)
    M=exp_inv(j)*prod(1/(1-r*x)for x in D)*(1/max(D)-r)
    H=src['G_clip']
    def gm(n):return (2*sum(upper(F(y[str(2*n)]),n)for y in G))**n
    zeta={n:gm(n) for n in range(2,33)}
    def excess(k):
        return min(w*F(k**k*(n-k)**(n-k),n**n)/H**(n-k)for n,w in zeta.items()if n>=k)
    mt=upper(2*M/r**3+sig*upper(24*M/r**5))
    gt=upper(excess(2)+sig*upper(excess(4)))
    trial=F('.0176246526')
    fm=upper(j/r+mt*(W/trial)**2)
    fn=N12*upper(W/trial,3)
    fg=upper(H+gt*(W/trial)**2)
    h1=tau*tau-a*a;h2=tau*tau-z*z
    assert beta>fm*upper(a*a/h1)+fn*upper(z*z/h2)
    rhs=cost+fm*upper(h1)+fn*upper(h2)/2+area*fg*tau/2
    assert rhs<trial
    assert (trial+beta*a)**2<F('.000596777582')
    assert src['B_lower']>F('5.37153949')*F('.000596777582')
    print('fixed test < .0176246526, square < .000596777582, ratio > 5.37153949')
if __name__=='__main__':check()
