"""Independent checks for both predictions and the zero-total-momentum polynomial."""
from edge import *
from decimal import Decimal as D,localcontext
from itertools import combinations
def decimal(w):return D(w.numerator)/D(w.denominator)
def check_time():
    # Expand each initial single-edge monomial without using the H formulas.
    edges=[(i,sign,tuple(j for j in legs if (j==i)==(sign>0))) for i in legs for sign in (1,-1)]
    with localcontext()as ctx:
        ctx.prec=60
        h0=decimal(h)
        q0=list(map(decimal,q))
        weight=[]
        for i in legs:
            I=((-u[i]*h0).exp()-(-(81-u[i])*h0).exp())/(81-2*u[i])
            weight.append(h0*decimal(w0[i])/I)
            assert abs(weight[i]-decimal(W[i]))<D('1e-17')
        phosph,back=bounds()
        def rows(s,tau):
            assert 0<=tau<=s<=h0
            P=[(-a*(h0-s)).exp()for a in q0]
            B=[(-a*(s-tau)).exp()for a in q0]
            V=[(-a*tau).exp()for a in q0]
            L=[(-a*s).exp()for a in q0]
            phi=D()
            fwd=[Counter()for i in legs]
            rev=[Counter()for i in legs]
            for i,sign,E in edges:
                T=tuple(t for t in legs if t not in E)
                x=weight[i]*sign*prod(P[t]for t in E)
                y=x*prod(B[t]for t in T)
                for sets,r,lag,basis in [(E,x,L,fwd),(T,y,V,rev)]:
                    for m in sets:
                        z=tuple(k for k in E if k!=m)

                        for a in range(len(z)+1):
                            for S in combinations(z,a):
                                basis[m][S]+=r*prod(lag[k]for k in z if k not in S)
                phi+=x*prod(L[t]for t in T)
            assert abs(phi)<=decimal(phosph)
            for i in legs:
                for S,u0 in rev[i].items():
                    assert abs(u0)*prod(V[j]for j in S)<=decimal(back[i][S])
            return fwd
        from price import difference,v
        for a in range(33):
            s=h0*a/32
            for b in range(9):
                x=rows(s,s*b/8)
            ref=difference(h*a/32)
            for i in legs:
                for S,u0 in ref[i].items():
                    z=x[i][S]-decimal(v[i])*(-sum(q0[j]for j in legs if j!=i and j not in S)*s).exp()
                    assert abs(z-decimal(u0))<D('1e-17')
    print('297 reverse times, 396 signed coefficients')
def check_polynomial():
    # Compare independently ordered label vertices in the physical forward orientation.
    from static import m,move,v
    sys.path.insert(0,str(folder.parent/'cubic_control'))
    import lift
    mass=Counter()
    for i in legs:
        a=lift.id0[axes[i]]
        legs0=bytes(lift.id0[axes[j]]for j in legs if j!=i)
        for b in range(3):
            for pair in combinations(range(2),b):
                C=bytes(legs0[j]for j in pair)
                A=lift.without(legs0,pair)
                for k in range(4-b):
                    for H,x in lift.vertex(a,C,k):
                        for c in [1,-1]:
                            J=bytes(sorted(z if c==1 else 122-z for z in H+A))
                            mass[J]+=v[i]*F(x,2*lift.B)
    assert all(lift.mom(y)==lift.zero for y in mass)
    s2=sum(x*x*lift.mul(y)*500**len(y)/prod(lift.q[j]for j in y)for y,x in mass.items())
    cert=load('density_tri_sharp/static')
    assert len(mass)==cert['size'] and out(s2)==cert['gamma2']
    print(len(mass),'weighted monomials',out(s2))
def check_calibration():
    sys.path.insert(0,str(folder.parent/'density_tri_variance'))
    import verify
    ref=verify.base()
    checks=load('density_tri_variance/verify')
    assert ref=={k:checks[k]for k in ref}
    def coef(z):return F(load('density_tri_sharp/checked')[z])
    assert coef('M2')>F(ref['gaussian_total'])
    print('OU comparison',ref)
if __name__=='__main__':
    check_time()
    check_polynomial()
    check_calibration()
