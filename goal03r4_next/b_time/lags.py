"""Change the gradient form on the remaining positive lags using the six common coefficients."""
from b_inputs import *
pairs=[(j,r) for j in range(1,4) for r in range(j)]
w={(j,r):R(3-r)/14 for j,r in pairs}
v={(j,r):R(2-r)/14 for j,r in pairs if j>r+1}
A2=R('.021594'); A4=R('.103204')
def part():
    n=(6,12,24)
    x4=[(1+R(2)/a)**R('.25')/sq(R(b)) for a,b in zip(n,(10,19,46))]
    def term(u,y):return sq(R(n[u]*n[y])/48)*x4[y]*d4[u]
    def coeff(k,t):return old.leg(k,*t)
    av=[[sum(q*coeff(k,t)[u] for t,q in w.items()) for k in J] for u in (0,1)]
    def price(t,c):
        A=[[abs(coeff(k,t)[u]-c*av[u][k]) for k in J] for u in (0,1)]
        v0=R(0)
        for i in J:
            j,k=(i+1)%3,(i+2)%3
            v0+=(A[0][j]*term(j,k)+A[0][k]*term(k,j)+A[1][i]*g2[i])**2/n[i]
        return c*A2+sq(v0)
    out=R(0)
    for t,q in v.items():
        # Fit a multiple of the same six-time mean; use only interval-certified upper values.
        a,j=min((price(t,R(j)/1000).b,j) for j in range(970,1101))
        display('target,c scale,gradient',str(t),j,a)
        out+=q*a**2
    display('retained vs previous norm, squared ratio',sq(out),A2,out/A2**2)
    return sq(out)
def later(excess):
    # Direct replacement of the weighted sums of b_lower/mart.py.
    a2=part()
    mass=sum(v.values())
    a42=A4**2*sq(mass*R(2)/3)
    shift=R(206)
    leading=sq(shift*a2**2+a42*excess)
    hp=lag=mean=bad=R(0)
    c=R('57.82')**2
    T=excess**(R(10)/11)*c**(R(1)/11)
    for (j,r),q in v.items():
        l=j-r-1
        coef=[old.leg(k,j,r)[0] for k in J]
        H2=sq(sum((x*y)**2 for x,y in zip(coef,d2))/12)
        H4=sq(sum((x*y)**2 for x,y in zip(coef,d4))/12)
        FB=min((H4*R('39.15'))**2,conditioned.joint2(H2,H4,'50'))
        hb=sq(FB/3)/1000
        W=sq(H2**2/500+hb**2)
        M=hb+sq(R('.002')/3)*R('.008767')**R('.25')*H4
        delta=sq(l*W**2+l*(l-1)*W*M)
        lag+=q*(delta+hb)**2
        mean+=q*(l*M+hb)**2
        hp+=q*H2**2
        active=sq(R('.002')*(shift*H2**2+sq(R(5)/3)*H4**2*excess))
        drift=sq((shift*FB+H4**2*c*T)/3)/1000
        bad+=q*(l*active+(l+R('.5'))*drift)**2
    grad=a2**2+lag+2*a2*min(sq(lag).b,sq(mean).b)
    total=sq(grad/500+(2*hp+(leading+sq(bad))**2)/10**6)
    display('retained masses and variance terms',mass,sq(lag),sq(mean),sq(grad),sq(hp),leading,sq(bad),total)
    return total.b
def compare():
    iv.dps=45
    ex=mart.receipt()+mart.tail()
    m=mart.upper(ex)
    y=later(ex)
    display('full, retained, weighted old repriced',m,y,sq(R(2)/3)*m)
    return m,y
if __name__=='__main__':
    compare()
    prior.rebase.guard()
