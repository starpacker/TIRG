"""Rational verification of the all-frequency and causal energy inequalities.
Run check_residual.py for the discrete Riccati and shell certificates."""
from check_residual import F, P1, A2, weights, cap, bounds, check, ROWS
from functools import lru_cache

# beta ceiling, delta, mixture, shift, spectral center, Young multiplier, B*.
# Middle five integer entries are in 1e-5 units.
CERTS = [
    ('0.02', 1723, 34840, 7702, 813, 56137, '38'),
    ('0.04', 1743, 36874, 13258, 1718, 60306, '17'),
    ('0.06', 1764, 39025, 18140, 2722, 64791, '11'),
    ('0.08', 1785, 41240, 22421, 3844, 69469, '5.8'),
    ('0.1', 1805, 43484, 26388, 5066, 74206, '5.8'),
    ('0.12', 1825, 45719, 30083, 6387, 78934, '3.25'),
    ('0.14', 1844, 47886, 33658, 7783, 83527, '3.25'),
    ('0.15625', 1857, 49587, 36478, 8969, 87153, '3.25'),
    ('0.16', 1861, 49974, 37134, 9243, 87974, '2.4'),
    ('0.17', 1868, 50971, 38853, 9990, 90140, '2.4'),
    ('0.18', 1876, 51941, 40573, 10745, 92261, '2.4'),
    ('0.19', 1882, 52869, 42245, 11511, 94319, '2.4'),
    ('0.2', 1889, 53789, 43957, 12274, 96356, '2.4'),
    ('0.21', 1895, 54670, 45661, 13039, 98356, '2'),
    ('0.22', 1901, 55526, 47345, 13808, 100313, '2'),
    ('0.228', 1905, 56191, 48703, 14424, 101863, '2'),
    ('0.232', 1907, 56516, 49368, 14734, 102615, '2'),
    ('0.234', 1908, 56674, 49701, 14886, 103000, '2'),
]

@lru_cache(None)
def sixth(ref):
    return 4*P1*sum(weights(ref,i)[1]**2*F((i+1)**9-i**9,9*128**9) for i in range(128))

def dynamic(ref,t,row):
    delta,theta,f,y,l=(F(x,10**5) for x in row[1:-1])
    target=F(row[-1])
    B,H,g,_,j2,j4=bounds(ref,t)
    j6=sixth(ref)
    alpha=1/(1-H[3])
    e=[alpha*h for h in H[:3]]
    A=F(1,24)-delta
    p=F(3,4)*(9-A2/delta)
    C=F(1,8)
    check(0<theta<1 and 0<f<1 and 0<y<F(1,2) and A>0 and p>0 and l>0,'domain')
    b=p*y*y/(1-2*y)
    W=l*(t+b)/2
    h=l*6*C*f-3*theta*y-l/2
    cj=(4*(1-theta)**2*j2+max(0,1-6*theta+8*theta**2)*j4)/9
    cz=theta**2*(j4+j6/3)
    q=2*l*theta*f-cj
    u=(1-theta)**2/A+theta**2/C-q*alpha
    v=theta**2*(1-2*y)/(4*p)-q*e[2]
    check(u>0 and v>0,'positive residual price')
    _,(u0,u1,u2),k=cap(ref,t,ROWS[ref],v/u)
    c0=(1-theta*f)*g-3*t*theta*y+l*(12*C*t*f+b)/2+(q*e[0]-u*u0)/(2*l)
    c1=theta*y/2-l*C*f*f/2+(q*e[1]-u*u1-cz)/(2*l)
    c2=(q*e[2]+u*u2)/(2*l)
    check(c2>0,'convex in z')
    c=c0-c1*c1/(4*c2)
    return c-target*W,W,h,v/u,k

def main():
    prev=F(0)
    check([F(r[0]) for r in CERTS]==list(ROWS),'same mass partition')
    for row in CERTS:
        ref=F(row[0])
        lo=dynamic(ref,prev,row)
        hi=dynamic(ref,ref,row)
        check(lo[2:]==hi[2:],'source slope, residual penalty and dual multiplier')
        margin=min(lo[0],hi[0])
        print(ref,'B*',row[-1],'margin-, W+, |h|+ (1e-6)',
              int(margin*10**6),int(hi[1]*10**6)+1,1+int(-hi[2]*10**6))
        check(0<lo[1]<=hi[1]<F('.17') and -F('.39')<hi[2]<0,'clock and source')
        check(margin>F('.001'),'strict positive margin')
        prev=ref
    check(prev==F('.234'),'coverage')
    print('PASS: dynamic Ward margins')
if __name__=='__main__':
    main()
