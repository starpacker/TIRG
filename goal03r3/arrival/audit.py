"""Independent rational cells for departure, direct checks for the global witness."""
from fractions import Fraction as Q
from math import isqrt


def above(x):
    b = 10**9
    u = Q(isqrt(int(x*b*b))+1,b)
    assert u*u>=x
    return u


def near():
    # No chord or tangent in b: monotonicity of U, d and opposite endpoints.
    maxima = []
    for wide, cuts in [(False,[50,52,54,56,58,60,65,75,150]),(True,[50,55,65,150])]:
        worst = Q(-1)
        for s in range(150,181,2):
            S = s+2
            rho = Q(1) if s==180 else 1-Q(3816,S*S)
            for i,j in zip(cuts,cuts[1:]):
                a,A = Q(i,100),Q(j,100)
                l,w = above(1/a),above(44/a)
                def d(x):
                    return (x-3)/6+Q('1.17')*l/s
                def U(x):
                    m = Q(25,12) if wide else w/x
                    return ((x*x-3*x+3)/6+x*x/264-(45+Q('40.5')*x)*l/(50*s)
                            -Q(1000,s*s)/a-Q('.9')*m/s-Q(1400,s*s)*above(1+m*m)/a)
                # Analytic U without square root rounding is larger than the
                # evaluated left endpoint, and increasing throughout b>=2.9.
                assert d(Q('2.9')) < 0
                assert (2*Q('2.9')-3)/6-Q('.81')*l/s>0
                assert U(Q(4))>Q('.4') and Q(5,6)-Q('.81')*l/s>Q('.8')
                assert 2*Q('.4')*Q('.8') > rho/(12*a)
                for j in range(100):
                    lo = Q('2.9')+Q(11*j,1000)
                    hi = lo+Q(11,1000)
                    if d(hi)<=0:
                        continue
                    diff = rho*d(hi)/(2*a)-max(U(lo),0)**2
                    if wide or s==180:
                        assert diff<0
                    else:
                        diff *= A*A*S*S/4000
                        assert diff<Q('.0408')
                    worst = max(worst,diff)
        maxima.append(worst)
    print('coarse cells, near price upper, wide unscaled loss upper',*map(float,maxima))


def weak():
    # Replace the p grid by W/p >= 1.5+.5a+5.5a^2; a=p-1.
    # low p: residual times p = a^2(1+.5a+1.5a^2).
    # high p: residual = a^3-2.5a^2+2.5a-.5, increasing from >0.
    a = Q('.4')
    assert (1+a)**2<2 and a**3-Q('2.5')*a*a+Q('2.5')*a-Q('.5')>0
    assert 5**2<4*3*Q('2.5')
    c = Q('.00099')*110**2/6
    margin = Q('.06')-(Q('2.6')-c/2)**2/(4*Q('5.5')*c)
    assert margin>0
    print('second move, quadratic minimum slack',margin)


def far():
    # Use Hx<=r||Gx||/4 + 20.5 r^2. Show even a weaker D test suffices.
    h = Q('.001')
    for M,R,d in [(Q('1.4'),150,Q('.000004')),(Q('1.5'),110,Q('.000003'))]:
        a = 1/M
        l = M*R
        # With H(y) retained, lower at all l>=MR (separately drop positive
        # fourth and linear term combination where it helps).
        assert h/6-(1+a)/l**2>0
        A = 1/Q(24)-a*above(4*h*d)/(4*h)-(1+a)/12
        B = (1+a)/(4*h)-Q('20.5')*a*a
        assert B>0 and A+2*B/l**2<0
        assert h/144+A/l**2+B/l**4>d
        penalty = Q('5.74')*a*a*above(h*d)/l
        assert penalty<2*d
        ratio = (d-penalty-250/l**4)*64000*M**6
        assert ratio>1
        print('far departure ratio',M,float(ratio))


def cells():
    # Independent millionth-grid accounting with both derivatives of C.
    t,w = Q(401),Q(701)
    h = Q('1e-6')
    u = Q('.00025')*t**3
    tax = h*(Q('.25')*t**3+500*u*(Q('.00075')*t**2+1)
             +500*Q('.0002475')*w**3*Q('.0007425')*w**2)
    assert tax<100000
    assert Q('.0408')*24*(1+h/150)**4<Q('.98')
    print('cell tax incl both derivatives',float(tax))
    assert Q('.00025')*150**3-Q('.954')*150-700>0
    # At v>=t>=150 the second move compensates the decrease of C(t,v).
    b,c,d = Q('.0002475'),Q('.00025'),Q('2.66')
    z = 150**2
    assert (b*z-d)*(3*b*z-d) > c*z-Q('1.954')
    assert 6*b*b*z-4*b*d > c


if __name__=='__main__':
    weak()
    far()
    near()
    cells()
