"""Original A observable, exact finite exposure decomposition at physical stationarity."""
from fractions import Fraction as F
from math import prod,comb,factorial,ceil
from itertools import permutations,product
from pathlib import Path
from functools import cache
from mpmath import iv
from mpmath.libmp import to_rational
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'b_floor'))
import bound as b
sys.path.insert(0,str(here.parent/'grad_y_ext'))
import sharp as s
assert __debug__
iv.dps=45
def R(x):
    x=F(x)
    return iv.mpf(x.numerator)/x.denominator
def up(x,places=18):
    y=ceil(F(*to_rational(x._mpi_[1]))*10**places)
    return str(y//10**places)+'.'+str(y%10**places).zfill(places)
def low(x):return '-'+up(-x) if float(x.b)<0 else str(F(*to_rational(x._mpi_[0])))
def middle(x):return float(x.mid)
I=b.I
K=b.K
n=b.n
q=[k+F('2.974') for k in K]
h=F('.004')
u0=F('.001')
S0=[F(b.read('u_project/checked')['order'][str(r)]['s_root']) for r in (2,4,6,8,10,12,14)]
V={2:F('1.171432'),4:F('1045.700'),6:F('2320003')}
Vel={2:V[2],4:F('487.870'),6:F('791034')}
cn={2:F(0),4:F('.16013'),6:F('.10540')}
HF=b.read('b_floor/checked')['flow']
for p in (4,6):
    assert V[p]>=F(HF[str(p)]['H'])
    assert Vel[p]>=F(HF[str(p)]['nonzero']) and cn[p]<=F(HF[str(p)]['cn'])
assert F(b.read('channel/rescale')['full']['upper'])<=V[2]
def assert_orbit():
    a,d,c=(1,0,0),(-1,-1,0),(1,2,0)
    assert all(x+2*y+z==0 for x,y,z in zip(a,d,c))
    for x,y in permutations((a,d,c),2):
        def direct(z,p,s):
            r=tuple(z[p[t]]*s[t] for t in I)
            return min(r,tuple(-i for i in r))
        arc=[(direct(x,p,z),direct(y,p,z)) for p in permutations(I) for z in product((1,-1),repeat=3)]
        assert len(set(arc))==12 and all(arc.count(w)==4 for w in arc)
assert_orbit()
forced=b.read('force_review/high2')
rms=b.read('force_review/rms')
@cache
def field(i,p):
    return R(b.mode(i,p))
@cache
def D(i,p):
    if p==2:return R(rms[str(K[i])]['D'][0])
    return R(forced[str(K[i])][str(p)][0])**R(F(1,p))
@cache
def vel(i,p):
    if i is None:return R(V[p])**R(F(1,p))
    c=Vel[p]/((1+cn[p]*K[i])*n[i]*2**(p//2-1))
    return R(c)**R(F(1,p))
@cache
def row(i):
    # DB row, column l includes l=0, omits l=j. Active factor is -.36*l*(j-l).
    j=s.reps[K[i]]
    outputs={s.add(j,s.neg(l)):-F('.36')*sum(t*(x-t) for x,t in zip(j,l))-s.b for l in s.S if l!=j}
    assert len(outputs)==122
    p=6
    slope=max(abs(v)*s.up(F(1,s.K(k))) for k,v in outputs.items() if k in s.S)
    off=s.gaussian(outputs)[p]+slope*s.sqrtT[p]+s.cov(p,lambda r:s.W[r],s.normal)+s.cov(
        p,lambda r:s.S0[r],s.volume)+s.mixed_du(0,p)+s.cov(p,lambda r:s.W[r],s.mul)+s.up(122)*s.W[12]**2/2
    # Exact L^6 Gaussian whole-field radius, via cumulants of ||Z||².
    var=[1/s.q(k) for k in s.S]
    a=[F(1)]
    for j in range(1,7):
        c=F()
        for k in range(1,j+1):
            cum=2**(k-1)*factorial(k-1)*(sum(t**k for t in var)+k*s.b**2/s.m**(k-1))
            c+=comb(j-1,k-1)*cum*a[j-k]
        a.append(c)
    diag=F('1.974')+(s.up(a[-1],12)+S0[5])**2/2
    return R(s.up(diag**2+off**2))
@cache
def interp(fun,i,rho):
    p,q=(2,4) if rho>=F(1,4) else (4,6)
    assert F(1,q)<=rho<=F(1,2)
    coeff=(rho-F(1,q))/(F(1,p)-F(1,q))
    return fun(i,p)**R(coeff)*fun(i,q)**R(1-coeff)
@cache
def G(i,rho):
    if rho>=F(1,3):
        return D(i,2)**R(6*rho-2)*D(i,3)**R(3-6*rho)
    return D(i,3)**R(12*rho-3)*D(i,4)**R(4-12*rho)
@cache
def U(i,p):
    if p==2:return R(rms[str(K[i])]['U'][0])
    assert p in (4,6)
    j=s.reps[K[i]]
    inputs=s.pairs[j]
    def u(k,l):
        return ((s.K(k)-K[i])*s.q(k)+(s.K(l)-K[i])*s.q(l))/(50*(s.q(k)+s.q(l)+q[i]))
    # Complex output, use its phase-averaged real part.
    T={k:{} for k in s.S}
    for k,l in inputs:
        T[s.neg(k)][l]=u(k,l)/(2*s.q(k))
        T[k][s.neg(l)]=u(k,l)/(2*s.q(k))
    A={k:{k:1} for k in s.S}
    cumul=[F()]
    for power in range(1,p+1):
        B0={k:s.Counter() for k in s.S}
        for k,middle in A.items():
            for l,a in middle.items():
                for t,c in T[l].items():B0[k][t]+=a*c
        A=B0
        cumul.append(2**(power-1)*factorial(power-1)*sum(A[k].get(k,F()) for k in s.S))
    assert cumul[1]==0 and 2*cumul[2]==sum(2*u(k,l)**2/(s.q(k)*s.q(l)) for k,l in inputs)
    moments=[F(1)]
    for r in range(1,p+1):
        moments.append(sum(comb(r-1,j-1)*cumul[j]*moments[r-j] for j in range(1,r+1)))
    z=R(moments[p]*2**p/comb(p,p//2))**R(F(1,p))
    # Cross term linear in nonzero W: use complex row, ||Wperp||_r.
    vv=s.Counter()
    for k,l in inputs:
        if k!=s.o:vv[l]+=4*u(k,l)**2/s.q(l)
    vv=[(vv[x]+vv[s.neg(x)])/2 for x in s.S]
    mom=[F(1)]
    for r in range(1,13):
        mom.append(s.round_up(sum(comb(r-1,j-1)*2**(j-1)*factorial(j-1)*sum(x**j for x in vv)*mom[r-j] for j in range(1,r+1))))
    linear=min(R(mom[s.exponent(p,r)//2])**R(F(1,s.exponent(p,r)))*R(s.W[r]) for r in range(p+2,25,2) if s.exponent(p,r)<=24)
    zero=R(2*abs(u(s.o,j))*S0[p-1])*(R(s.circle(K[i],2*p))+R(b.rt(b.single(i,2*p),2*p)))
    twice=R(max(abs(u(k,l)) for k,l in inputs if k!=s.o and l!=s.o)*s.W[2*p]**2)
    return z+linear+zero+twice

@cache
def path(i,rho,kind):
    if kind=='v':return interp(vel,i,rho)
    if kind=='T':return R('.2438596609207')/iv.sqrt(n[i])
    if kind=='U':return interp(U,i,rho)
    z=R('1.012411')*interp(vel,None,rho)
    if kind=='row':return z*row(i)
    assert kind=='J'
    return z*(R(F(2,n[i]))**R(rho+F(1,2048)))/iv.sqrt(2)

# A cell is a tuple of same-time field indices. Distinct times may have arbitrary dependence.
@cache
def pay(fields,force,i,kind):
    k=sum(map(len,fields))
    candidates=[]
    if kind=='v':candidates.append(pay(fields,force,i,'U')+pay(fields,force,i,'T'))
    for p in range(4,17,2):
        for a in (range(6,13) if any(f>=0 for f in force) else [0]):
            r=F(1)-F(k,p)-sum(F(a,24) if f>=0 else F(1,-f//10) for f in force)
            if kind=='row':r-=F(1,6)
            if kind in ('row','J'):r-=F(1,2048)
            if r<F(1,6) or kind=='T' and r<F(1,2):continue
            r=min(F(1,2),r)
            def val(f):
                if len(f)==2 and f[0]!=f[1] and p>=6:
                    t=next(j for j in I if j not in f)
                    return R(b.pair(t,p))
                return prod(field(j,p) for j in f)
            v=path(i,r,kind)*prod(val(f) for f in fields)*prod(G(j,F(a,24)) if j>=0 else drift((-j)%10,-j//10,False) for j in force)
            candidates.append(v)
    assert candidates,(fields,force,i,kind)
    return min(candidates,key=middle)

def omit(f,k):return f[:k]+f[k+1:]
def base(fi,fg,fj):
    # Replace P_q(g f_j) by its diagonal plus one integral with D_{g f_j}.
    x,y=R(0),R(0)
    for l,i in enumerate(fi):
        a=omit(fi,l)
        for k,j in enumerate(fg+fj):x+=pay((a,omit(fg+fj,k)),(j,),i,'v')
        for k,j in enumerate(fj):y+=pay((a,fg,omit(fj,k)),(j,),i,'v')
    return x,y
def deriv(fi,fg,fj):
    x,y=R(0),R(0)
    for l,i in enumerate(fi):
        a=omit(fi,l)
        x+=pay((a,fg+fj),(),i,'row')
        for k,j in enumerate(fj):y+=pay((a,fg,omit(fj,k)),(j,),i,'row')
        if a:
            x+=pay((fg+fj,),(i,),a[0],'J')
            for k,j in enumerate(fj):y+=pay((fg,omit(fj,k)),(i,j),a[0],'J')
    return x,y

W=((6,-4,1),(-4,1,0),(1,0,0))
f=((0,),(1,),(0,1),(1,1))
def entries():
    for i,j,c in [(0,1,3),(2,1,1),(0,3,1)]:
        g=(2,1) if c==3 else (2,)
        yield f[i],g,f[j],c
        yield f[j],g,f[i],-c
def intact(fi,fg,fj,p):
    v=R(0)
    for l,i in enumerate(fi):
        a=omit(fi,l)
        for k,j in enumerate(fj):
            val=-(10*p+j)
            v+=pay((a,fg,omit(fj,k)),(val,),i,'row')
            if a:v+=pay((fg,omit(fj,k)),(i,val),a[0],'J')
    return v
def kernels(fi,fg,fj):
    i,g,j=[sum(q[k] for k in w) for w in (fi,fg,fj)]
    x,y,z=R(i*h),R(j*h),R((i-g-j)*h)
    def E(x):return iv.exp(x)
    def I(x,l):
        if float(x.a)==float(x.b)==0:return R(1)
        return E(l*x)*(E(x)-1)/x
    def Q(x,l):
        return E(l*x)*((l*x-1)*(E(x)-1)+x*E(x))/(x*x)
    def A(u,v):return W[u-1][v-1]*E(-u*x)*I(-v*y,0)/u
    def B(u,v):return W[u-1][v-1]*E(-u*x-v*y)/(u*v)
    d=a=b=c=t=R(0)
    for k in range(3):
        m=sum(A(u,v) for u in range(k+1,4) for v in range(1,4))
        d+=m*I(z,k)
        a+=abs(m)*Q(x,k)
        for l in range(3):
            n=sum(B(u,v) for u in range(k+1,4) for v in range(l+1,4))
            b+=abs(n)*I(x,k)*I(y,l)
            c+=abs(n)*Q(x,k)*I(y,l)
            t+=abs(sum(W[u-1][v-1]*E(-u*x)/(u*v) for u in range(k+1,4) for v in range(l+1,4)))*Q(x,k)
    return d,a,b,c,t
def time():
    data=[]
    tot=[R(0)]*6
    linear=[R(0),R(0)]
    delta=[R(0),R(0)]
    for fi,fg,fj,k in entries():
        S=R(sum(q[i] for i in fj))
        d,a,bm,c,z0=kernels(fi,fg,fj)
        x,y=base(fi,fg,fj)
        u,v=deriv(fi,fg,fj)
        static=R(0)
        for r,i in enumerate(fi):
            linear[i]-=R(F(k,3))*S*d
            delta[i]-=R(F(k,3))*S*(d-1)
            for t,j in enumerate(fj):
                static+=pay((omit(fi,r)+fg+omit(fj,t),),(j,),i,'v')
        stay=R(h)*z0*min(intact(fi,fg,fj,4),intact(fi,fg,fj,6),key=middle)
        t=[R(h)*S*a*x,bm*y,R(h)*S*a*u,R(h)*c*v,static,min(stay,R(h)*(S*a*u+c*v),key=middle)]
        for idx,val in enumerate(t):tot[idx]+=R(F(abs(k),3))*val
        data.append(dict(i=fi,g=fg,j=fj,k=k,kernel=[up(z) for z in [d,a,bm,c,z0]],
                         costs=[up(z) for z in t]))
    same=[pay(((1,1,2),),(),0,'v'),pay(((0,1,2),),(),1,'v')]
    L=sum(abs(k)*v for k,v in zip(linear,same))
    err=sum(abs(k)*v for k,v in zip(delta,same))
    K0=R('.72')*field(0,2)*R(b.pair(0,4))
    F0=L+tot[0]+tot[1]+tot[5]
    loss=err+tot[0]+tot[1]+tot[4]+tot[5]
    return dict(rows=data,linear_coeff=[up(abs(k)) for k in linear],delta_coeff=[up(abs(k)) for k in delta],
                linear=up(L),delta=up(err),terms=[up(q) for q in tot],curvature=up(K0),
                F_direct=up(F0),loss_direct=up(loss),abs_F=up(min(F0,loss+K0,key=middle)),abs_loss=up(min(loss,F0+K0,key=middle)))

def sensor():
    # Noisy phase, single-exposure and increments by Lyons--Zheng
    def inc(i,r):
        return R(6)**R(F(1,6))*iv.sqrt(2*R(h*r+u0))+R(h*r)*vel(i,6)
    def m(i,p):
        return sum(comb(p//2,r)**2*factorial(r)*R(u0)**r*
                   (field(i,p-2*r)**(p-2*r) if p>2*r else 1) for r in range(p//2+1))**R(F(1,p))
    prod0=m(1,12)*m(2,12)
    per=[]
    for u,v,c in ((1,1,6),(1,2,8),(1,3,2),(2,2,1)):
        val=R(F(c,u*v))*prod0*(inc(0,u)*inc(1,v)+inc(1,u)*inc(0,v))
        per.append(val)
    total=sum(per)
    return dict(noisy12=[up(m(i,12)) for i in [1,2]],terms=list(map(up,per)),RMS=up(total),M2=up(total**2))
def noisy_p(i,p):
    return sum(comb(p//2,r)**2*factorial(r)*R(u0)**r*
               (field(i,p-2*r)**(p-2*r) if p>2*r else 1) for r in range(p//2+1))**R(F(1,p))
def noise_pair(p):
    m=p//2
    return sum(comb(m,i)**2*factorial(i)*comb(m,j)**2*factorial(j)*R(u0)**(i+j)*
               R(b.raw(1,2,p-2*i,p-2*j)) for i,j in product(range(m+1),repeat=2))**R(F(1,p))
@cache
def drift(i,p,rev):
    # Real plane score integration by parts, forward moments only.
    assert p in (4,6)
    var=[1/(a+F('2.974')) for a in b.S.values()]
    m=F('.824')
    cum=[F()]+[2**(j-1)*factorial(j-1)*(sum(v**j for v in var)+j*m*m/F('2.974')**(j-1)) for j in (1,2,3)]
    b0=cum[1]**2+cum[2] if p==4 else cum[1]**3+3*cum[1]*cum[2]+cum[3]
    rk=(R(b0)**R(F(1,p))+R(S0[p//2-1]))**2
    C=p*(1+K[i])*R('.5')+R(F(p-1,2))*rk+R('.04')*(p-2)*K[i]*iv.sqrt(rk/2)
    v=vel(i,p)
    return v/2+iv.sqrt(C+v*v/4)+(2*v if rev else 0)
def directed(u,v):
    x=R(h*u);y=R(h*v);nu=R(u0)
    A=2*(x+nu)
    B=2*(y+nu)
    det=A*B-nu**2
    c2=field(2,2)**2+nu
    main=iv.sqrt(det*noise_pair(2)**2+c2*nu**2*(A+B-2*nu)/2)
    single=double=q1=R(0)
    cd4=noise_pair(4)
    c12=noisy_p(2,12)
    d12=noisy_p(1,12)
    def m12(t):return R(720)**R(F(1,12))*iv.sqrt(t)
    for i in [0,1]:
        j=1-i
        p=x*drift(i,4,True)
        q=y*drift(j,4,False)
        # One Gaussian in the other half is independent of the drift,
        # except for the known conditional central sensor contraction.
        single+=cd4*(iv.sqrt(B+nu*j)*p+iv.sqrt(A+nu*i)*q)
        a=x*drift(i,6,True)
        d=y*drift(j,6,False)
        double+=(2*noise_pair(6)+c12*d12)*a*d/3
        q1+=m12(B)*a+m12(A)*d
    d2=R(6)**R(F(1,6))*iv.sqrt(2*(x+y)+6*nu)+(x+y)*vel(1,6)
    extra0=noisy_p(2,6)*d2*R(144)**R(F(1,6))*iv.sqrt(det)/6
    extra1=c12*d2*q1/6
    return [main,single,double,extra0,extra1]
def direct_sensor():
    rows=[]
    val=R(0)
    for i,j in product(I,repeat=2):
        if not W[i][j]:continue
        cost=directed(i+1,j+1)
        val+=R(F(abs(W[i][j]),(i+1)*(j+1)))*sum(cost)
        rows.append(dict(u=i+1,v=j+1,costs=list(map(up,cost))))
    return dict(rows=rows,RMS=up(val),M2=up(val**2),drift4=list(map(up,[drift(i,4,False) for i in [0,1]])),
                drift6=list(map(up,[drift(i,6,False) for i in [0,1]])))
def main():
    assert F(b.read('force_cv/checked')['norm_upper'])<=F('.2438596609207')
    return dict(time=time(),sensor=sensor(),direct_sensor=direct_sensor(),row=[up(row(i)) for i in [0,1]],
                velocity_U={p:list(map(up,[U(i,p) for i in [0,1]])) for p in (2,4,6)},
                modes={p:list(map(up,[field(i,p) for i in I])) for p in (4,6,8,10,12)})
if __name__=='__main__':print(json.dumps(main(),indent=2))
