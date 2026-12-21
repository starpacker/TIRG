"""Moments of the solenoidal polynomial at the true physical marginal."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'grad_y_ext'))
from sharp import *
from math import factorial
@cache
def U(i,j):
    k=add(i,j)
    if k not in grid:return F()
    return ((K(i)-K(k))*q(i)+(K(j)-K(k))*q(j))/(50*(q(i)+q(j)+q(k)))
@cache
def pure():
    # ||U_f(Z)||^2 in white variables. The constant subtraction is inside Wick ordering.
    sq=F()
    second=Counter()
    for k in S:
        for i,j in pairs[k]:
            a=U(i,j)**2/(q(i)*q(j))
            sq+=2*a
            second[i]+=4*a
    # Round each Q_ij to a fine grid to do the quartic contraction with integers.
    unit=10**16
    table={k:[(grid[i],grid[j],int(U(i,j)*unit)) for i,j in pairs[k]] for k in S}
    terms=Counter()
    for lab in table.values():
        for i,j,u in lab:
            for a,b,v in lab:
                terms[tuple(sorted((i,j,-a,-b)))]+=u*v
    Q={v:q(k) for k,v in grid.items()}
    ws=F()
    for word,val in terms.items():
        ws+=F(val**2*prod(factorial(i) for i in Counter(word).values()),24*unit**4)/prod(Q[t] for t in word)
    hs=up(sq/2)
    # Frobenius error of symmetrization of the uncontracted pair.
    eps=up(sum(1/(q(i)*q(j)) for k in S for i,j in pairs[k]))/unit
    fourth=up(ws)+eps*(2*hs+eps)
    return [sq,F(),up(sum(t*t for t in second.values())),F(),fourth]

@cache
def vars_matrix(kappa,zero):
    # column mass K+kappa on the nonzero subspace, zero on the uniform column denotes omission.
    row=Counter()
    col=Counter()
    for k in S:
        for i,j in pairs[k]:
            if i==o and not zero:continue
            z=4*U(i,j)**2/q(j)/(K(i)+kappa if i!=o else zero)
            row[k]+=z
            col[i]+=z
    a=list(row.values())+list(col.values())
    return max(a),sum(v*v for v in a)/2,a

@cache
def mat_cost(kappa,zero,p):
    # trace-moment estimate in the Hermitian dilation.
    t,v,A=vars_matrix(kappa,zero)
    m=p//2
    a=prod(range(1,p,2))*v*t**(m-2)
    b=(p-1)**m*sum(x**m for x in A)/2
    return up(min(a,b),p)
@cache
def lincost(p):
    z=[]
    for kappa in (0,9,36,144):
        for zero in (1,4,9,18,36,81):
            if zero>kappa+9:continue
            for r in range(p+2,25,2):
                j=exponent(p,r)
                if j>32:continue
                # norm^r = (zero*s^2 + T + (kappa-zero) w^2)^(r/2)
                def pay(a):
                    if not a:return S0[r]**r
                    # expand (T + c w^2)^a <= (81+c)^(a-1) w^(2a-2) (T+c w²)
                    raw=grad[r][a-1]
                    if kappa>zero:raw+=(kappa-zero)*min(mixed[r][a],grad[r][a-1]/9)
                    return (81+kappa-zero)**(a-1)*raw
                Wm=up(sum(comb(r//2,a)*zero**(r//2-a)*pay(a) for a in range(r//2+1)),r)
                z.append((mat_cost(kappa,zero,j)*Wm,(kappa,zero,r,j)))
    return min(z)

@cache
def flat(kappa):
    return up(max(sum(U(i,j)**2/(K(i)+kappa)/(K(j)+kappa) for i,j in pairs[k] if i!=o and j!=o) for k in S))
def twice(p):
    r=p*2
    c=2*max(abs(U(o,i)) for i in N)
    zero=c*mixed_du(0,p)
    m=[]
    for k in (0,9,27,54,81,150,300,800):
        x=up((81+k)**(p-1)*(B[r]+k*W[r]**r),p)*flat(k)
        m.append(x)
    return zero+min(m)
def run():
    cf=pure()
    assert F('1.054841')<cf[0]<F('1.054842')
    raw=hermite(cf,6)
    result={}
    for p in (4,6,8,10,12):
        u=up(raw[p//2],p)
        b,choice=lincost(p)
        a=twice(p)
        result[p]=dict(gaussian=show(u),linear=show(b),choice=choice,quadratic=show(a),upper=show(a+b+u))
    return dict(gaussian_coef=list(map(show,cf)),cost=result)
if __name__=='__main__':print(json.dumps(run(),indent=2))
