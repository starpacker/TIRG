"""Dual transfer constants. Argument is the previous proof's dual/ directory."""
import sys
sys.path.insert(0,sys.argv[1])
from check import *
print('--- joint pressure transfer ---')
counts=Counter(tuple(u+v for u,v in zip(i,j)) for i in modes for j in modes)
remaining=F(1)
M=0
for n in sorted(counts.values(),reverse=True):
    used=min(remaining*n,1)
    remaining-=F(used,n)
    M+=used
    if not remaining:break
assert not remaining and M<F('66.019')
E=F('2.71828')
assert E<sum(F(1,factorial(j))for j in range(12))
a=rho*F(2,3)*(9/E+rt(24*M)*rt((F(3,2)/E)**3))
print('band fourth, rho |DW|^2',float(M),float(a))
g2=rt(a)*F('.028617')
g4=rt(rho,4)*rt(F(2,3)*(9*2/E+rt(24*M)*rt((F(3)/E)**3)))*27*F('.028617')
assert g4<27*g2
def eq(m):
    h=F('.002182')*rt(rho**(m-1),2*m)*rt(F(m+1,m-1)**7)
    return h+g2*(1+(priced(m)/V(m)-F('.463'))/r2)
print('e_m',*[float(eq(m)) for m in range(3,7)])
def total(w,partial):
    t=sum(reps[k]*w(k)*sum(F(str(y))+F(1,10**12) for y in le[str(k)]['gauss_norm_sq'][1:]) for k in reps if any(k))
    low=rt(partial+76*t)
    C=0;K=0;B=defaultdict(F)
    for k in modes:
        if not any(k):continue
        v=0
        for i in modes:
            j=tuple(x-y for x,y in zip(k,i))
            if j not in modes:continue
            b=w(k)*F((dot(i,j)+21)**2)/((dot(i,i)+F(5,2))*(dot(j,j)+F(5,2)))
            v+=b;B[i]+=b
        K=max(K,v);C+=v
    B=max(B.values())
    high=rt(2*C+120*B+40*K)*d[5]
    zv=rt(rho*(w((0,0,0))*F('42.3')**2+(low+high)**2))
    ev=min(eq(m)*rt(sum(reps[k]*w(k)*rt(rho*table[k][m],m)for k in reps))for m in range(3,7))
    print('low d5 Z eV total',*[float(x) for x in [low,high,zv,ev,zv+ev]])
    return zv+ev
u=total(lambda k:F(1),4673)
v=total(wt,107)
print('Hminus coefficient',float(rt(rho)*u+rt(a)*v),'sd coefficient',float(rt(rho)*v))

assert u<F('400.728') and v<F('130.081')
assert rt(rho)*u+rt(a)*v<2690 and rt(rho)*v<402
