from fractions import Fraction as Q
knots=[(0,0,0),(50,0,0),(210,1220,0),(290,4000,0),(450,4000,0),(600,4000,81)]
# units 1/1000
def verify(a,l,b,y,m,c):
    d=(m-l)/(y-a)
    e=(c-b)/(y-a)
    z=max(0,m*m/2-l)
    h=-b+c*c/2+c/2+2*e
    return (Q(22,8100)*(1-b/Q(81,1000))*y*y+122*m+6372*c+2*y*d
       -Q(9400,10000)*l*a+z*y/9+(m*c-b)* (y if m*c>b else a)+h*(81*y if h>0 else 9*a))
def run():
    for (x,l,b),(y,m,c) in zip(knots,knots[1:]):
        n=10*(y-x)
        def p(i):return Q(x)+Q(i,10),Q(l*n+(m-l)*i,1000*n),Q(b*n+(c-b)*i,1000*n)
        h,i=max((verify(*p(i),*p(i+1)),i) for i in range(n))
        print(x,float(h),float(p(i)[0]))
        assert h<50
    assert verify(*[Q(x) for x in [600,4,Q(81,1000),601,4,Q(81,1000)]])<0
if __name__=='__main__':run()

