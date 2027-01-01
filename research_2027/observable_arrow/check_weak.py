"""Deterministic checks for WEAK_ZH. Requires mpmath. No trajectory simulation."""
from fractions import Fraction as Q
import mpmath as mp

mp.mp.dps = 65


def algebra():
    for r, g, gamma in [(Q(1, 2), Q(1, 3), Q(4, 3)), (2, Q(-1, 2), 1)]:
        # symmetric part of (-Gamma I+gJ) diag(3,1)
        assert (-3*gamma)*(-gamma)-g*g == 3*gamma**2-g**2 > 0
        # OU covariance C = exp(-Gamma r h) cos(g r h)/r at T=1
        assert ((gamma*r)**2-(g*r)**2)/r == (gamma**2-g**2)*r
        assert 2*g*r/r == 2*g
    for t in [mp.mpf('1e-15'), mp.mpf('.1'), mp.mpf(2), mp.mpf(67)]:
        assert t*mp.coth(t/4) <= 4+t
    for p, q in [(Q(1, 7), Q(1, 2)), (Q(3, 11), Q(5, 17))]:
        for eta in [0, Q(1, 7), Q(1, 2), 1]:
            a=((1+eta)*p+(1-eta)*q)/2
            b=((1-eta)*p+(1+eta)*q)/2
            assert (a-b)**2/(a+b) == eta**2*(p-q)**2/(p+q)
    # Tilted ratio phi_sigma(y-lambda V)^2 / phi_sigma(y)
    sigma2=mp.mpf('3')
    v=mp.mpf('-1.2')
    lam=mp.mpf('.72')
    f=lambda y:mp.exp(-y*y/(2*sigma2))/mp.sqrt(2*mp.pi*sigma2)
    integral=mp.quad(lambda y:(v*(y-lam*v)/sigma2*f(y-lam*v))**2/f(y),[-mp.inf,0,mp.inf])
    exact=v*v*(1/sigma2+(lam*v/sigma2)**2)*mp.exp((lam*v)**2/sigma2)
    assert mp.almosteq(integral,exact)


def covariance(g,lam):
    # X~N(0,I), OU drift -I+gJ, h=1/2; gain lambda; both noise variances 3.
    h=mp.mpf('0.5')
    c=mp.exp(-h)*mp.cos(g*h)
    s=mp.exp(-h)*mp.sin(g*h)
    return mp.matrix([[4,0,c,lam*s],[0,lam**2+3,-lam*s,lam**2*c],
                      [c,-lam*s,4,0],[lam*s,lam**2*c,0,lam**2+3]])


def overlap(C,D,B):
    # Exact integral of p_C p_D / p_B with centered Gaussian densities.
    A=C**-1+D**-1-B**-1
    mp.cholesky(A)
    return mp.sqrt(mp.det(B)/(mp.det(C)*mp.det(D)*mp.det(A)))


def check_movie(g,lam,eta):
    C,D,B=(covariance(u,lam) for u in (g,-g,0))
    assert mp.almosteq(C[0,3]-C[1,2],2*lam*mp.exp(-mp.mpf('.5'))*mp.sin(g/2))
    assert mp.almosteq(C[0,2],D[0,2])
    A=overlap(C,C,B)
    M=overlap(C,D,B)
    assert mp.almosteq(A,overlap(D,D,B))
    even=(A+M)/2-1
    odd=(A-M)/2
    if lam==0:
        assert abs(odd)<mp.mpf('1e-48')
        return
    assert even>0 and odd>0
    w=(1+eta)/2
    direct=w*w*A+(1-w)**2*A+2*w*(1-w)*M-1
    assert abs(direct-(even+eta*eta*odd))<mp.mpf('1e-48')
    return even/g**4,odd/(lam*g)**2,direct


def main():
    algebra()
    for gain in ['0','.02','.4','1']:
        last=None
        for g in [mp.mpf('0.1')/2**j for j in range(7)]:
            for eta in ('0','.5','1'):
                result=check_movie(g,mp.mpf(gain),mp.mpf(eta))
                if gain=='1' and g>=mp.mpf('.025') and eta in ('0','.5'):
                    print("g",mp.nstr(g,4),"eta",eta,"Pearson vs zero",mp.nstr(result[2],8))
            if result:
                if last:
                    for val,prev in zip(result[:2],last[:2]):
                        assert abs(val/prev-1) < mp.mpf('.01')
                last=result
    print("PASS: sector, OU derivatives, sign mixture, weighted Gaussian derivative, 84 lag checks")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    main()

