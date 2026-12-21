"""Exact polynomial drift inequalities and finite-time moment majorants."""
from fractions import Fraction as F
from math import comb,prod
import json
assert __debug__
delta=F('.115')
beta=F('.824')
def tidy(x):
    x=list(x)
    while len(x)>1 and not x[-1]:x.pop()
    return tuple(x)
def add(*polys):
    return tidy(sum(a[j] for a in polys if len(a)>j) for j in range(max(map(len,polys))))
def scale(c,x):return tidy(c*t for t in x)
def mul(x,y):
    z=[F()]*(len(x)+len(y)-1)
    for i,u in enumerate(x):
        for j,v in enumerate(y):z[i+j]+=u*v
    return tidy(z)
def eval_at(x,t):
    if t in ('-','+'):
        return x[-1]*(-1 if t=='-' and len(x)%2==0 else 1)
    result=F()
    for v in reversed(x):result=v+t*result
    return result
def sturm(P):
    S=[P,tidy(i*P[i] for i in range(1,len(P)))]
    while len(S[-1])>1:
        a,b=S[-2:]
        while len(a)>=len(b):
            a=add(a,scale(-a[-1]/b[-1],(F(),)*(len(a)-len(b))+b))
        assert a!=(0,)
        S.append(scale(-1,a))
    assert S[-1][0]
    return S
def variations(S,t):
    values=[eval_at(P,t) for P in S]
    signs=[v>0 for v in values if v]
    return sum(i!=j for i,j in zip(signs,signs[1:]))
def check(P,x,y):
    S=sturm(P)
    X,Y=variations(S,x),variations(S,y)
    assert eval_at(P,x)>0 and eval_at(P,y)>0 and X==Y
    return dict(interval=[str(x),str(y)],sign_changes=[X,Y])
def drift(A,b):
    # Establish LU <= A-bU, with U=y^2+delta*v and v=||phi||^2.
    d=delta
    y=(F(),F(1))
    z=(beta,F(1))
    L=add((A/2-1-122*d,),mul(y,z),scale(F(1,6),mul(mul(y,z),mul(z,z))),
          scale(-b/2,mul(y,y)))
    result={'A':str(A),'b':str(b),'zero_mode':check(L,'-','+')}
    m=add(y,scale(3*d,z))
    for k,r,s in [(9,-F(5,2),F(3)),(81,-F(12),F(6))]:
        g=add((-d+b*d/2,),scale(-F(1,2),mul(z,add(y,scale(d,z)))),
              scale(1/(24*d),mul(m,m)),
              scale(k,((-1+F('.01215'))*d-F('.005')*m[0],F('.02')-F('.005')*m[1])))
        assert g[2]>0 and eval_at(g,r)<0 and eval_at(g,s)<0
        H=add(L,scale(-F(3,2)/d,mul(g,g)))
        result[k]=dict(g_endpoints=[str(eval_at(g,x)) for x in (r,s)],
                       exterior=[check(H,'-',r),check(H,s,'+')])
    return result

def poly(A,t,l):
    return [comb(l,j)*t**(l-j)*prod(A+4*r for r in range(j,l)) for j in range(l+1)]

def main():
    a=F('30.41')
    t=F('.012')
    result=[drift(a,F()),drift(F('30.46'),F('.27'))]
    return dict(delta=str(delta),drift=result,
        t=str(t),asc_U_powers={l:list(map(str,poly(a,t,l))) for l in (1,2,3)},
        root_shift={l:str((a+4*(l-1))*t) for l in (1,2,3)})
if __name__=='__main__':
    print(json.dumps(main(),indent=2))
