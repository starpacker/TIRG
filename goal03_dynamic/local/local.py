"""Finite triangular exposure kernel, exact rational weights and interval price."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial
from pathlib import Path
from mpmath import iv
from mpmath.libmp import to_rational
import json
assert __debug__
iv.dps=45
R=iv.mpf
h=R('.004')


def up(x):
    k=10**14
    p=-((-F(*to_rational(x._mpi_[1]))*k)//1)
    return str(p//k)+'.'+str(p%k).zfill(14)


def r(x):
    return R(x.numerator)/x.denominator


def kernels():
    W=[[6,-4,1],[-4,1,0],[1,0,0]]
    K=[[sum(F(W[u][v],(u+1)*(v+1)) for u in range(i,3) for v in range(j,3))
         for j in range(3)] for i in range(3)]
    def mon(i,k):
        return F((i+1)**(k+1)-i**(k+1),k+1)
    for a,b in product(range(3),repeat=2):
        if a+b>2:
            continue
        integral=sum(K[i][j]*mon(i,a)*mon(j,b) for i,j in product(range(3),repeat=2))
        assert integral==int(a+b==0)
    s,t,z=[sum(abs(K[i][j])*f(i) for i,j in product(range(3),repeat=2))
           for f in (lambda i:1,lambda i:i,lambda i:i+F(1,2))]
    assert (s,t,z)==(F(20,3),F(7,3),F(17,3))
    # Test T=q^a s^b r^c directly on the exposure segments and by the two
    # triangles. For the anchored version split each strip l<=q+r<l+1 into
    # q<=l (remaining triangles) and l<q<l+1 (absorbed by the anchor).
    for a,b,c in product(range(7),repeat=3):
        if a+b+c>6:
            continue
        scale=F(factorial(a)*factorial(c),factorial(a+c+1))
        direct=sum(W[i][j]*scale*(i+1)**(a+c)*(j+1)**b/(b+1)
                   for i,j in product(range(3),repeat=2))
        triangle=anchor=F(0)
        for i,j in product(range(3),repeat=2):
            g=K[i][j]*mon(j,b)
            triangle+=g*scale*(a+c+1)*mon(i,a+c)
            anchor+=g*sum(comb(c,k)*(-1)**k*(i+1)**(c-k)*mon(i,a+k)
                          for k in range(c+1))
            anchor+=g*sum(c*comb(c-1,k)*(-1)**k*F(i**(a+k+1),a+k+1)*mon(i,c-1-k)
                          for k in range(c))
        assert direct==triangle==anchor
    return K,s,t,z


def main():
    K,s,t,z=kernels()
    V,F4,F6=R('1.631'),R('10500'),R('170000000')
    n=[6,12,24]
    k=[9,18,45]
    W6=R(json.loads((Path(__file__).resolve().parents[1]/'ten'/'radii.json').read_bytes(),parse_float=str)['W']['6'])
    b=[6**(R(1)/6)/iv.sqrt(R('2.974')+j)+W6/iv.sqrt(2)*(R(2)/m)**(R(1)/6) for j,m in zip(k,n)]
    q=[R('2.974')+9*sum(j*j for j in i) for i in product(range(-3,4),repeat=3) if sum(j*j for j in i)<=9]
    a=R('.824')
    m4=(sum(1/u for u in q)+a*a)**2+2*sum(1/u**2 for u in q)+4*a*a/R('2.974')
    R2=(m4**R('.25')+W6)**2
    assert len(q)==123 and R2<R('6.275')
    A=[]
    for i in (0,1):
        v=(F4/(2*n[i]))**R('.25')
        D=2*(1+k[i])+R('1.5')*R2+R('.08')*k[i]*iv.sqrt(R2/2)
        A.append(v/2+iv.sqrt(D+v*v/4))
    # High-order short tangent and pointwise derivative envelopes.
    rate=R('.02')**2*35512/(4*455)
    assert 2048*rate*3*h<R('.2')
    J=iv.exp(3*h*(rate*R('51.964')/R('.2')-1))
    theta=R('.012')
    beta=R('.645')-16*theta
    u0=1476/beta
    L=3600
    assert L>u0 and R('31.5')/L<theta
    U=iv.sqrt(L)*(1+1476*iv.sqrt(u0/L)*iv.exp(theta*(u0-L))/(beta*L-1476))**(R(1)/64)
    assert 32<R('.2')*270
    G=iv.sqrt(270)*(1+iv.exp(R('51.964')-R('.2')*270))**(R(1)/64)
    H=U/2+R('.36')*G
    def y(rho):
        a=r(rho)-R(1)/2048
        assert R('.25')<=a and a<=R('.5')
        return J*V**(2*a-R('.5'))*F4**(R('.5')-a)
    def joint(x1,x2,rho):
        # dual norm of the two cost coefficients for the common shell allocation
        d=r(rho)
        return y(rho)/iv.sqrt(2)*sum((x*(R(2)/m)**d)**(1/(1-d))
                          for x,m in zip([x1,x2],n))**(1-d)
    def inc(m):
        return R(6)**(R(1)/6)*iv.sqrt(2*h*m)+h*m*(F6/(4*n[0]))**(R(1)/6)
    # One branch has length r, the other q+s. Their sum never exceeds four.
    diff=2*inc(2)
    assert diff<2*b[0]
    x1=6*b[1]*A[1]
    x2=6*b[1]*A[0]+diff*A[1]
    coeff=b[2]/3
    p=F(5,12)
    anchor=coeff*joint(x1,x2,p)
    linear=coeff*joint(10*x1,19*x2,p)
    nonlinear=coeff*H*y(p-F(1,64))*(x1+x2)
    product_term=coeff*joint(A[1]**2,3*A[0]*A[1],F(1,3))
    Fbound=r(s)*anchor+r(t)*h*(linear+nonlinear+product_term)
    Kbound=R('.72')*b[0]*b[1]*b[2]
    return dict(kernel=[[str(u) for u in row] for row in K],mass=[str(v) for v in (s,t,z)],
                radial_L2=up(R2),modes_L6=list(map(up,b)),drift_L4=list(map(up,A)),J2048=up(J),
                sqrtU64=up(U),sqrtA64=up(G),derivative_remainder_L64=up(H),
                common_branch_mode_difference_L6=up(diff),anchor=up(anchor),
                variation_components=list(map(up,(linear,nonlinear,product_term))),
                anchored_cost=up(r(s)*anchor),correction_cost=up(r(t)*h*(linear+nonlinear+product_term)),
                F_abs_upper=up(Fbound),curvature_abs_upper=up(Kbound),loss_abs_upper=up(Kbound+Fbound),
                sign=None)


if __name__=='__main__':
    print(json.dumps(main(),indent=2))
