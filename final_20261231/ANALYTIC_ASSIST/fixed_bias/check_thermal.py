"""Uniform eventual thermal gradient floor. Rational proof, no field runs."""
from fractions import Fraction as F
from math import isqrt
from check_bias import P0, A2, check

def root_below(q,n=10**6):
    return F(isqrt(int(q*n*n)),n)

def round_up(y,n=10000):
    return F(int(y*n)+1,n)

def floor_shell(lo,z,U,g,cells=40):
    # Piecewise constant omega,d, exact integral of k*(2d-d^2 I).
    Q=72*U-324*g
    G=U*2/9
    total=F(0)
    for i in range(cells):
        k=F(2*i+1,2*cells)**2
        y=9*k-lo
        w=root_below(y*y+y*z/3+Q/36+4*A2*k*G/3)
        check(w>F('.234'),'positive cross term')
        d=F(int(10**6*2/(w+y+z/6)),10**6)
        check(d>0,'trial sign')
        moments=[F((i+1)**j-i**j,j*cells**j) for j in [5,7,9]]
        m,u,v=moments
        I=((w-lo)**2*m+18*(w-lo)*u+81*v+((w-lo)*m+9*u)*z/3
           +Q*m/36+4*A2*G*u/3)/(4*w)
        val=2*d*m-d*d*I
        total+=F(val*10**15//1,10**15)
    return F(int(4*P0*total*10**5)-1,10**5)

def upper(hi,g):
    # Solve scalar comparisons strictly outwards
    radial=F('4.19')-(9-9*A2/8)*g
    z=round_up(9*hi+root_below(81*hi**2+18*radial)+F(1,10**6))
    check(radial+hi*z-z*z/18<0 and z>9*hi,'radial sign')
    loss=F('.715')
    source=F('22.68')+F('.7')*z
    h=hi*z/(2*loss)
    y=h+root_below(h*h+z*source/loss)+F(1,10**6)
    U=round_up(y/2-z*z/72)
    r=z*z/72
    hold=2*U+2*r
    check(U>3*r and 2*loss*(2*U)/z>hi,'energy monotonicity')
    check(loss*hold*hold/z-hi*hold>source,'energy sign')
    return z,U

def main():
    check(5*A2/6 < F('.285')**2,'active absorption')
    worst=F(1)
    for j in range(12):
        lo,hi=F(234*j,12000),F(234*(j+1),12000)
        g=F(0)
        steps=[]
        for _ in range(5):
            z,U=upper(hi,g)
            g_new=floor_shell(lo,z,U,g)
            check(g_new>0,'positive progression')
            g=max(g,g_new)
            steps.append(int(g*10**5))
        worst=min(worst,g)
        print('[%d,%d]/12000:'%(lo*12000,hi*12000),steps, 'x1e-5')
    print('Worst lower gradient floor',worst,float(worst))
    check(worst>F('.345'),'uniform target')

if __name__=='__main__':
    main()

