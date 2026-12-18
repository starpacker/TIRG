"""No solver, no Fourier floating point. Verify frozen spectral norm certificate."""
from sharp import *
def verify(table):
    C,Q=data()
    L=F(sum(Q.values()),sum(C.values()))
    rows=[tuple(map(int,p.split())) for p in Path(__file__).with_name(table).read_text().splitlines()]
    assert len(rows)==len(Q)
    T=Counter()
    for (orbit,v),w in zip(Q.items(),rows):
        assert len(w)==3 and min(w)>=0 and sum(w)>0
        for (i,j),p in zip(orbit,w):
            inc=F(v*p,2*sum(w))
            T[i]+=inc
            T[j]+=inc
    assert sum(T.values())==sum(Q.values())
    U=max(T[g]/n for g,n in C.items())
    print('quartic range',float(L),float(U))
    return L,U
def check():
    L,U=verify('weights.tsv')
    assert F('42.50717498562451')<L<=U<F('42.5071749856253')
    c=F(3*1000**2,2)
    print('memory rate',float(c/U)**(1/3),float(c/L)**(1/3))
    assert F('32.8001884368650')**3<c/U<=c/L<F('32.8001884368654')**3
    import sharp
    j=sharp.S.index((0,0,0))
    a=sharp.A.pop(j)
    k=sharp.S.pop(j)
    try:
        _,M=verify('missing.tsv')
    finally:
        sharp.A.insert(j,a)
        sharp.S.insert(j,k)
    assert M<F('41.347')
    t=F('.04')
    assert M+4*t*F('6.5')+6*t*t+t**4<L
    assert F('6.5')**2>M
    # Positive real coefficient extremal.  v = scale times unit-L2 polynomial
    # with A6(v)=1.  Lower and upper on |(2/3) c_* min S5|.
    assert F('2.07')**6*U**2<144000<F('2.08')**6*L**2
    h,g=F(1,1000),F(1,50)
    m=F(2,3)*F('32.8')*h*g/12*F('2.07')**5*L*F(9,2)*(L-1)*t
    n=F(2,3)*33*h*g/12*F('2.08')**5*U*F(81,2)*7
    assert m>F('.4') and n<20
    print('magnitude bounds on active subleading coefficient',float(m),float(n))
if __name__=='__main__':
    assert __debug__
    check()
