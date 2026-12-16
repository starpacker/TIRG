"""Outer validation on exact small operators and analytic tail integrals only."""
import os,sys
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
from pathlib import Path
import numpy as np
from fractions import Fraction as F
from mpmath import mp
mp.dps=110
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'bridge'))
import reduce as rd
import leg_price as lp
import series as series
def exact():
    # Invariant law pi=(1,2,3)/6 for a reversible toy P. Q need not be reversible.
    P=np.array([[5,2,3],[1,13/2,5/2],[1,5/3,22/3]],object)
    P[1,1],P[1,2],P[2,1],P[2,2]=F(13,2),F(5,2),F(5,3),F(22,3)
    P=P*F(1,10)
    Q=np.array([[2,7,1],[4,2,4],[6,1,3]],object)*F(1,10)
    pi=np.array([1,2,3],object)*F(1,6)
    assert (pi@P==pi).all() and (P*pi[:,None]==P.T*pi[None,:]).all()
    U=np.array([[1,2,3],[-3,2,-1],[2,-1,4]],object)
    V=np.roll(U,1,1)*np.roll(U,-1,1)
    h=F(1,1000)
    a=np.array([1-h*F('.975')*(i+F('2.67')) for i in [9,18,45]],object)
    b=np.roll(a,1)*np.roll(a,-1)
    c=np.array(rd.observer.coefficients(),object)
    assert sum(c*(a**4-b**4))==0
    D,G=(Q@U-a*U)/h,(Q@V-b*V)/h
    D0,G0=(P@U-a*U)/h,(P@V-b*V)/h
    p=lambda n:np.linalg.matrix_power(Q,n)
    direct=((V*(p(4)@U)-U*(p(4)@V))*c).sum(1)/h
    acc=np.zeros(3,dtype=object)
    for j in range(4):
        s,t=c*a**(3-j),c*b**(3-j)
        Y=(s*V*(p(j)@D)-t*U*(p(j)@G)).sum(1)
        acc+=Y
        F0=p(j)@((s*b**j*V*D-t*a**j*U*G).sum(1))
        for r in range(j):
            C,E=s*b**r,t*a**r
            # Order of the two matrix multiplications checks lag j-r-1.
            DD=p(j-r-1)@D
            GG=p(j-r-1)@G
            S=h*p(r+1)@(C*G0*DD-E*D0*GG).sum(1)
            m=C*(V*(Q@DD)-Q@((P@V)*DD))-E*(U*(Q@GG)-Q@((P@U)*GG))
            F0+=S+p(r)@m.sum(1)
            assert all(pi@(V*(P@DD)-(P@V)*DD)==0)
            assert all(pi@(U*(P@GG)-(P@U)*GG)==0)
        assert (F0==Y).all()
    assert (acc==direct).all()
    # Absolute martingale clocks are disjoint and half-open.
    roots=range(48,64,4)
    assert [i+j for i in roots for j in range(4)]==list(range(48,64))
    assert len(set(i+r for i in roots for r in range(3)))==12
    assert sum(F(3-r,14) for j in range(4) for r in range(j))==1
    print('4-step exact matrices and 12 orthogonal clock groups OK')
def num(x):return mp.mpf(x.numerator)/x.denominator
def tail():
    qfun=lambda x:mp.erfc(x/mp.sqrt(2))/2
    n=lp.r.N
    for script,ds in [(lp.r,(36,72)),(lp.p,(19,38))]:
        assert script.N==n
        for r in script.ranks:
            q=lp.p.certify(n,int(r))
            p=qfun(num(q))
            # Check the binomial lower tail by a short positive sum.
            t=(1-p)**n
            c=t
            for k in range(1,int(r)):
                t*=p*(n-k+1)/((1-p)*k)
                c+=t
            assert c<mp.exp(-16)
            for w in script.radii:
                x=q+F(float(w))
                lo,hi=lp.p.qfun(x)
                assert num(lo)<qfun(num(x))<num(hi)
            for d in ds:
                a=8+num(q)
                assert 8*a-d+1>0
                # Exact tail integral via shifted Gaussian positive moments:
                # E[((N-q)/8)^d-1 ; N>=q+8].
                ph=mp.exp(-a*a/2)/mp.sqrt(2*mp.pi)
                I=[qfun(a),ph-num(q)*qfun(a)]
                for k in range(2,d+1):
                    I.append(8**(k-1)*ph+(k-1)*I[-2]-num(q)*I[-1])
                full=I[d]/8**d-I[0]
                assert 0<full<d*qfun(a)/(8*a-d+1)
    print('all rank quantiles, survival intervals, and ray prices OK')
    assert mp.exp(mp.mpf('.375'))<mp.mpf('1.455')
    assert np.max(series.caps*series.lam)<.8750001
    assert np.max(series.caps)<3e5
    p=series.caps[:,3:]
    for col in range(26):
        nominal=[F(float(x))**int(series.powers[col]) for x in series.grid[series.types[col]]]
        dif=[abs(F(float(y))-x) for x,y in zip(nominal,p[:,col])]
        assert max(dif)<F('1e-14')
    val=rd.grid()
    for x,y in zip(val,['.192944','.342547','.458022']):
        assert x<rd.R(y)
    assert rd.observer.mean_charge()<rd.R('.000002680185')
    assert rd.observer.second()<rd.R('.001158115')
    print('prefix e, o, w',*map(rd.show,val))
    print('charge, second',rd.show(rd.observer.mean_charge()),rd.show(rd.observer.second()))
if __name__=='__main__':
    exact()
    tail()
