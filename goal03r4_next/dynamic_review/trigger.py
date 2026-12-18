"""Direct layer-cake from T_gate support height and the corrected source conversion."""
from pathlib import Path
import csv,sys
import numpy as np
from mpmath import iv
from rebates import data
root=Path(__file__).resolve().parents[2]
old=root/'goal03r3'
src=root/'goal03r4_next/a_dynamic'
sys.path[:0]=[str(old/'gate_fix'),str(old/'clock')]
import weight,normal
R=iv.mpf
iv.dps=47
def pmax(h):
    q=normal.cdf((393+h)*100000).b
    return min((q*α+β).b for j in range(44,97) for α,β in [weight.conversion(R(j)/4)])
def run():
    L=R('1.37');δ=R('.30')
    q=1-iv.exp(-(L+δ))
    assert q*R('1.12')<1 and 2*L*q>L+δ
    assert 1-iv.exp(-L)>iv.log(2)
    # At the support maximum lambda+H=a exp(delta).
    lam=1/(iv.exp(L)-1)
    assert (1-lam/((lam+1)*iv.exp(δ))-q).a<=0
    limit=[23760,29700,35640,40000,45000,50000,60000,70000,80000,100000,120000,150000,210000,300000,550000,1000000,2740000]
    with (old/'gate_soft/spheres.csv').open() as f:
        a=csv.reader(f)
        d=np.array([int(k[1:]) for k in next(a)[4:]])
        v=np.array([list(map(int,row[4:])) for row in a])
    with np.load(old/'gate_soft/triggers.npz') as ar:
        T=ar['trigger']
        assert np.array_equal(v[:,0],T.max(1))
    assert T.shape==(96,4096) and v.shape==(96,len(d))
    maxima=v.max(0)
    P={k:pmax(int(d[maxima<k].max())) for k in limit[:-1]}
    assert P[limit[0]]<R('.000107165')
    print('q and first layer',q.b,P[limit[0]])
    def clamp(x,y):
        w=q*x/10**6-y
        if w<0:return R(0)
        if w>L+δ-y:return L+δ-y
        assert w>0 and w<L+δ-y
        return w
    c1,c2=weight.correction()
    with (old/'gate_pair/products.csv').open() as f:
        rows=list(csv.reader(f))
    assert len(rows)==96
    for i in range(3):
        s=R(24+6*i)/1000
        b=R('.99')*s
        tail=sum(P[k]*(clamp(l,b)-clamp(k,b)) for k,l in zip(limit[:-1],limit[1:]))
        # Geometric exponent recovered directly from two log-products.
        a,z=[R(sum(int(row[5+4*i+j]) for row in rows))/10**13 for j in range(2)]
        logmean=(a+z)/2+iv.log((iv.exp((z-a)/2)+iv.exp((a-z)/2))/2)
        main=s*c1*(1-iv.exp((logmean-16)/(96*4096)))+b*c2
        due=16*(main+tail+(L+δ)*R('4e-9'))
        print('theta',24+6*i,'total',due.b)
        if i==0:assert due<R('.000143696729636')
    # Lower confidence check and payments.
    rows=(src/'counts.txt').read_text(encoding='utf8').splitlines()
    H=list(map(int,rows[-2].split()[1:]))
    p=[R(int(x))/10**9 for x in rows[-1].split()[1:]]
    assert len(H)==len(p)==11
    prices=data();n=2**18
    for k,u in zip(H,p):
        r=R(k)/n
        assert r>u>0 and k*iv.log(r/u)+(n-k)*iv.log((1-r)/(1-u))>32
    base=R(0);end=R(0);delta=[]
    for x,(l,r,m,t) in zip(p,prices):
        base+=x*m;end+=x*t;delta.append(t-m)
    ordinary=16*(base-max(k[2] for k in prices)*R('4e-9'))/10**9
    extra=(end-base-max(delta)*(P[limit[0]]+R('4e-9')))/10**9
    print('ordinary and terminal excess',ordinary.a,extra.a)
    assert ordinary>R('.000001600638859') and extra>R('.000000084525737')
    assert 11*iv.exp(-32)<R('1.4e-13')
if __name__=='__main__':
    assert __debug__
    run()
