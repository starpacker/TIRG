"""Rational certificate, original stationary M1. No trajectory calculations."""
from pathlib import Path
import sys
from functools import lru_cache
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'fixed_bias'))
from check_bias import F, check, isqrt, P0, P1, AHI, ALO, A2, ceildiv
from check_energy import riccati

# upper beta, potential times 1e4, lower eigenvalue times 1e4, Young parameter times 100.
ROWS = {
    F('0.02'): ((-5290, -6975, -1360, 2106), 4275, 3017),
    F('0.04'): ((-4748, -7820, -1547, 2146), 2934, 2994),
    F('0.06'): ((-4041, -8676, -1749, 2180), 1513, 2975),
    F('0.08'): ((-3152, -9527, -1965, 2208), 46, 2964),
    F('0.1'): ((-2071, -10364, -2188, 2227), -1457, 2960),
    F('0.12'): ((-800, -11178, -2416, 2239), -2962, 2962),
    F('0.14'): ((653, -11962, -2643, 2243), -4452, 2969),
    F('0.15625'): ((1955, -12576, -2824, 2242), -5633, 2978),
    F('0.16'): ((2270, -12715, -2865, 2241), -5905, 2980),
    F('0.17'): ((3138, -13080, -2974, 2238), -6616, 2986),
    F('0.18'): ((4041, -13438, -3081, 2234), -7315, 2992),
    F('0.19'): ((4971, -13789, -3185, 2230), -7986, 2998),
    F('0.2'): ((5941, -14135, -3288, 2224), -8670, 3004),
    F('0.21'): ((6936, -14477, -3388, 2218), -9337, 3010),
    F('0.22'): ((7963, -14816, -3487, 2212), -9996, 3014),
    F('0.228'): ((8805, -15085, -3565, 2207), -10521, 3018),
    F('0.232'): ((9229, -15220, -3603, 2205), -10773, 3019),
    F('0.234'): ((9443, -15288, -3622, 2204), -10902, 3019),
}
EXTRA4 = {
    F('0.12'): ((-7924, -6667, -763, 1456), -1422, 3039),
    F('0.15625'): ((-6060, -7438, -1307, 1491), -3711, 3074),
    F('0.18'): ((-4286, -7963, -1771, 1541), -5085, 3102),
    F('0.2'): ((-2351, -8453, -2240, 1605), -6117, 3123),
    F('0.22'): ((92, -9015, -2790, 1691), -7002, 3140),
    F('0.234'): ((2159, -9461, -3225, 1764), -7504, 3149),
}
EXTRA6 = {
    F('0.12'): ((-15025, -2402, 917, 692), -342, 3226),
    F('0.15625'): ((-14366, -2489, 324, 734), -2459, 3292),
    F('0.18'): ((-13612, -2358, -274, 807), -3744, 3352),
    F('0.2'): ((-12633, -2082, -986, 912), -4674, 3401),
    F('0.22'): ((-11046, -1554, -2033, 1083), -5275, 3442),
    F('0.234'): ((-9322, -937, -3056, 1254), -5256, 3457),
}

def weights(ref,i,cells=128):
    z,q=F('1.7')+9*ref,5+70*ref
    k=F(2*i+1,2*cells)**2
    y=9*k-ref
    v=y*y+y*z/3+q/36+4*A2*k*F('.45')/3
    scale=10**6
    omega=F(isqrt(int(v*scale**2)),scale)
    d=F(int(2*scale/(y+z/6+omega)),scale)
    check(omega>ref and d>0,'profile')
    return omega,d

@lru_cache(None)
def bounds(ref,t,cells=128):
    # Terms in (1,z,Q,G). All sums first omit 4 pi.
    scale=10**16
    def ceil(x):
        return ceildiv(x.numerator*scale,x.denominator)
    j=g=g_hi=j2=j4=0
    b=[0]*4
    h=[0]*4
    for i in range(cells):
        w,d=weights(ref,i,cells)
        powers=[F((i+1)**n-i**n,n*cells**n) for n in (3,5,7,9)]
        j+=int(d*powers[0]*scale)
        g+=int(d*powers[1]*scale)
        g_hi+=ceil(d*powers[1])
        j2+=ceil(d*d*powers[1])
        j4+=ceil(d*d*powers[2])
        for offset,dest in [(0,b),(1,h)]:
            x,y,z=powers[offset:offset+3]
            u=w-t
            iv=[(u*u*x+18*u*y+81*z)/(4*w),(u*x+9*y)/(12*w),
                x/(144*w), A2*y/(3*w)]
            for k,v in enumerate(iv):
                check(v>=0,'positive coefficient')
                dest[k]+=ceil(d*d*v)
    j=4*P0*j/scale
    g=4*P0*g/scale
    b=[4*P1*x/scale/j**2 for x in b]
    h=[-4*P1*x/scale for x in h]
    h[0]+=2*g
    return b,h,g,4*P1*g_hi/scale,4*P1*j2/scale,4*P1*j4/scale

def cap(ref,t,row,penalty=F(0)):
    B,H,g,gh,_,_=bounds(ref,t)
    p,energy,r=row
    energy=F(energy,10000)
    r=F(r,100)
    p1,p2,p3,p4=(F(x,10000) for x in p)
    alpha=1/(1-H[3])
    e=[alpha*x for x in H[:3]]
    ell=81*A2/(4*r)
    v=[24*P1-162*e[0],18*t-162*e[1],ell-1-162*e[2]]
    coeff=B[3]+18*(ALO if p3<=0 else AHI)*p3
    f=[B[i]+coeff*e[i]+x for i,x in enumerate((-energy,p2,p4))]
    a0=162*alpha-r
    a1=alpha*coeff
    k=-(v[2]+penalty*a0)/(f[2]-penalty*a1)
    den=a0-k*a1
    check(k>0 and den>0,'dual coefficients')
    m=max(F(0),18*AHI*gh+k*(p1+18*t*p3))
    c=v[0]+k*f[0]+3*m/4
    b=v[1]+k*f[1]+m/3
    q=ell+penalty*den
    return (c+b*b/(4*q))/den, (c/den,b/den,q/den), k

def main():
    prev=F(0)
    fixed={F('.15625'):(423254,92292,43159,16527,46445,61929),
           F('.234'):(419621,89837,42463,22421,64415,86347)}
    for ref,row in ROWS.items():
        riccati(row[0],F(row[1],10000))
        B,H,g,gh,j2,j4=bounds(ref,ref)
        c,d=cap(ref,prev,row),cap(ref,ref,row)
        check(c[2]==d[2],'same dual multiplier')
        upper=max(c[0],d[0])
        check(prev<ref and g*10**6>419621 and j2*10**6<97887 and
              j4*10**6<44547 and upper*10**6<22452,'uniform interval')
        if ref in fixed:
            i,j,k,h,*_=fixed[ref]
            check(g*10**6>i and j2*10**6<j and j4*10**6<k and
                  d[0]*10**6<h,'fixed endpoint')
        print(ref,'g- J2+ J4+ gap+ endpoint+ (1e-6)',int(g*10**6),
              *(1+int(x*10**6) for x in (j2,j4,upper,d[0])),flush=True)
        prev=ref
    check(prev==F('.234'),'coverage')
    for penalty,rows in [(F('.004'),EXTRA4),(F('.006'),EXTRA6)]:
        for ref,row in rows.items():
            riccati(row[0],F(row[1],10000))
            c=cap(ref,ref,row,penalty)
            if ref in fixed:
                idx=4 if rows is EXTRA4 else 5
                check(c[0]*10**6<fixed[ref][idx],'fixed joint envelope')
            print(ref,penalty,'endpoint+ (1e-6)',1+int(c[0]*10**6),flush=True)
    print('PASS: score residual and joint envelopes')
if __name__=='__main__':
    main()
