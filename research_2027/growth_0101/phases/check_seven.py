"""Exact integrated thermal bounds with a moving seven-coordinate direction."""
from fractions import Fraction as F
from check_terminal import pi, a, C, n, root, up, down
beta=F('.15625')
G=F('1.08')
def bound(z,q,g,gradient):
    out=[F(0)]*4
    gv=F(0)
    N=256
    for j in range(N):
        l,r=F(j,N),F(j+1,N)
        k=((l+r)/2)**2
        y=9*k-beta
        w=root(y*y+y*z/3+q/36+32*C*k*g/3,10**8)
        d=down(2/(y+w+z/6),10**8)
        assert w>beta and d>0
        h=w-beta
        p=5 if gradient else 3
        r0,r1,r2=[4*pi*((r**i-l**i)/i) for i in (p,p+2,p+4)]
        gv+=up(d*r0.hi)
        vals=[(h*h*r0+18*h*r1+81*r2)/4,
              (h*r0+9*r1)/12,r0/144,8*C*r1/3]
        for j in range(4):
            out[j]+=down(((2*d*r0 if j==0 else 0)-(d*d/w)*vals[j]).lo)
    return out,gv

def main():
    if not __debug__:
        raise RuntimeError('Do not disable assertions')
    H,g=bound(F(3),F(20),F('.5'),True)
    assert H[3]<0
    denominator=1-C+162*H[2]
    assert denominator>0
    q0=(18*n.hi+18*a.hi*g*F('2.5')-162*(H[0]+G*H[3]))/denominator
    q1=(18*beta-162*H[1])/denominator
    print('Q upper coefficients',up(q0,10**6),up(q1,10**6))
    assert q0<6 and q1<F('5.4')
    assert 2*7*(F('6.1')+F('2.5')**2)<175
    assert 7*6+F('1.5')*F('5.4')**2+F('5.4')*F('.96')<95
    assert 3*F('5.4')+F(4,3)*175<252
    T,_=bound(F(1),F(100),7*G,False)
    assert max(T[1:])<0
    T0=T[0]+F('.96')*T[1]+95*T[2]+7*G*T[3]
    T1=3*T[1]+252*T[2]
    print('A lower coefficients',down(T0,10**6),down(T1,10**6))
    assert T0>F('.99') and T1>F('-.38')
    print('All moving direction inequalities certified.')

if __name__=='__main__':
    main()
