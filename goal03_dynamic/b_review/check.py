"""Independent B floor audit. No imports of the producing code or path data."""
from math import factorial,comb,prod
from itertools import product,permutations
from pathlib import Path
from decimal import Decimal as D,getcontext,ROUND_CEILING
from fractions import Fraction as F
import json
from functools import cache
getcontext().prec=72
assert __debug__
here=Path(__file__).resolve().parent
def read(k):return json.loads((here.parent/(k+'.json')).read_bytes())
receipt=read('b_floor/checked')
I=range(3)
K=(9,18,45)
n=(6,12,24)
P=list(map(D,('.09259','.051257','.02194')))
Q=[x+D('2.974') for x in K]
h=D('.004')
def root(v,k=2):return v**(D(1)/k)
def trim(v):return (v*D('1e32')).to_integral_value(rounding=ROUND_CEILING)*D('1e-32')
def shown(x):return format(x,'.19g')
def check(y,x,tol='1e-20'):
    assert abs(D(y)-x)<D(tol),(y,x)

def algebra():
    # Direct tensor coefficients of the entire mild decomposition at all rho corners.
    # Variables per leg: x,y,m+,m-,D+,D-,weighted reverse integral of v.
    count=0
    for w in ((1,0,0),(0,1,0),(0,0,1)):
        L=[2*c-sum(w) for c in w]
        for rho in product((0,1),repeat=3):
            for selected in product(range(7),repeat=3):
                x,y,p,r,d,e,t=([int(k==j) for j in selected] for k in range(7))
                left=right=0
                for i in I:
                    j,l=[z for z in I if z!=i]
                    X=x[j]*x[l]
                    Y=y[j]*y[l]
                    # Mild martingales recovered from endpoint variables.
                    f=y[i]-rho[i]*x[i]-d[i]
                    g=x[i]-rho[i]*y[i]-e[i]+2*t[i]
                    v2=2*(y[i]-x[i])-p[i]+r[i]
                    Tp=L[j]*p[j]*x[l]+L[l]*p[l]*x[j]
                    Tr=L[j]*r[j]*y[l]+L[l]*r[l]*y[j]
                    left+=4*w[i]*(X*y[i]-x[i]*Y)
                    right+=L[i]*(rho[j]+rho[l])*(X*p[i]-Y*r[i])
                    right+=f*Tp-g*Tr+d[i]*Tp-e[i]*Tr+2*t[i]*Tr
                    right+=L[i]*v2*(x[j]*y[l]+y[j]*x[l])
                assert left==right
                count+=1
    return count

def directions():
    a=((1,0,0),(1,1,0),(-2,-1,0))
    assert all(sum(x[q] for x in a)==0 for q in I)
    def line(i,s,p):
        t=tuple(i[p[q]]*s[q] for q in I)
        return min(t,tuple(-k for k in t))
    legs=[[line(i,s,p) for s in product((-1,1),repeat=3) for p in permutations(I)] for i in a]
    assert all(2*len(set(z))==size for z,size in zip(legs,n))
    for i in I:
        d=list(zip(*(legs[k] for k in I if k!=i)))
        assert len(set(d))==12 and all(d.count(c)==4 for c in set(d))
    return True

def spectrum():
    shell={k:9*sum(x*x for x in k) for k in product(range(-3,4),repeat=3) if sum(x*x for x in k)<=9}
    base={k:D(0) for k in shell}
    # Antisymmetrize the physical Jacobian on each elementary input/output.
    for i,Ki in shell.items():
        for j,Kj in shell.items():
            k=tuple(x-y for x,y in zip(i,j))
            if k not in base:continue
            d=D('.36')*sum(t*(x+y) for t,x,y in zip(k,i,j))
            assert d==D('.04')*(Ki-Kj)
            base[k]+=d*d
    return [(v,D(shell[i])+D('2.974')) for i,v in base.items()]

R=range(2,25,2)
w={};B={}
legs=read('stein_leg/checked')
perp=read('stein_perp/checked')['bounds']
grad=read('stein_perp/weighted')
ext=read('grad_y_ext/extend')
B[2]=D(read('stein_diss/block')['2']['0']['upper'])
w[2]=B[2]/9
for r in R[1:]:
    s,t=str(r),str(r//2)
    if r<=14:
        a,b=perp[s]['steps'][t]['value'],grad[s][str(r//2-1)]['bound']
    else:
        x=ext[s]['steps'][t]
        a,b=x['moment']['value'],x['gradient']['bound']
    B[r]=min(D(b),D(legs['TV2'][s]))
    w[r]=min(B[r]/9,D(a))

def velocity():
    spec=spectrum()
    def tail(p,j):
        def ex(t):
            val=t.exp()
            return val.quantize(D('1e-32'),rounding=ROUND_CEILING) if t>-70 else val
        u=D(1476)/D('.453')
        return D(50000)**p*(j*ex(D('95.324')-D('.3')*j)+
            D('.81')*1476*(10000*u).sqrt()/(4530-1476)*ex(D('.012')*(u-10000)))
    H=D('1.171432')
    G={}
    for a in range(5,96,5):
        x=D(a)/1000
        G[x]=-sum((1-2*x*t/q).ln() for t,q in spec)/2
    result={}
    for p,j,c0,orig in ((4,460,D('.165'),3912),(6,510,D('.110'),28863258)):
        upper=D(orig)
        old=j-5
        fac=D(p)/8
        c=1-D('.03058')*D(old).sqrt()
        assert c-D('.0004')*old>=c0>0
        first=fac*D('6.8832')*(old*(H if p==4 else D(3912))+tail(p-2,old))
        assert (first+D('.008')*tail(p,old))/(1-D('.0004')*old/c)<=upper
        a=1-D('.03058')*D(j).sqrt()
        c=a-D('.0004')*j
        for _ in range(10):
            nu=D(p)/2
            entropy=(nu-1)*upper.ln()-nu*H.ln()
            V=min(H*max(nu,entropy+z)/t for t,z in G.items())
            W=max(t for t,q in spec)*min(root(w[r]**2*H**(r-p)*upper**(p-2),r) for r in R if r>=p)
            cost=fac*(V.sqrt()+W.sqrt())**2
            nxt=(cost+D('.008')*tail(p,j))/(1-D('.0004')*j/a)
            assert nxt<=upper
            upper=nxt
        H=upper
        noz=cost+D('.008')*tail(p,j)/(1-c)
        for k,t in [('H',upper),('cn',c),('nonzero',noz),('curl_cost',cost)]:
            if k=='cn':check(receipt['flow'][str(p)][k],t)
            else:assert abs(D(receipt['flow'][str(p)][k])/t-1)<D('1e-11'),(p,k,receipt['flow'][str(p)][k],t)
        result[p]=[shown(H),shown(noz)]
    return result

@cache
def leg(i,r):
    z=min(w[r],B[r]/K[i])/(n[i]*2**(r//2-1))
    if 4<=r<=14:z=min(z,D(legs['leg'][str(K[i])][str(r)]['upper'])**r)
    return z
@cache
def ray(i,g):
    p=g.numerator//g.denominator
    if g!=p:
        u=(D(g.numerator)/g.denominator-p)
        return trim(ray(i,p)**(1-u)*ray(i,p+1)**u)
    t=D('3.14159265358979323846264338327950288419716939937510582').sqrt() if p%2 else D(1)
    for k in range(p,0,-2):t*=D(k)/2
    return trim(t*(root(1/Q[i]**p)*D('1e34')).to_integral_value(rounding=ROUND_CEILING)*D('1e-34'))
@cache
def joint(i,j,u,v,r):
    if not u or not v:return root(leg(i,r)**u*leg(j,r)**v,r)
    d=u+v
    g=F(1)
    if u*r>=2*d:g=min(g,F(2,n[i]))
    if v*r>=2*d:g=min(g,F(2,n[j]))
    if min(u,v)*r>=2*d:g=min(g,F(1,12))
    g=D(g.numerator)/g.denominator
    a=D(u)/d
    b=D(v)/d
    c=root((a/2)**u*(b/2)**v)
    return min(root(leg(i,r)**u*leg(j,r)**v,r),
               c*root((g*w[r])**d,r),
               c*root((g*B[r])**d/K[i]**u/K[j]**v,r))
@cache
def raw(i,j,k,l):
    ans=D()
    for u in range(k+1):
        for v in range(l+1):
            d=u+v
            a,b=k-u,l-v
            if not d:z=ray(i,a)*ray(j,b)
            else:
                costs=[]
                for r in R:
                    if r<d or (r==d and a+b):continue
                    gauss=(root((ray(i,F(a*r,r-d))*ray(j,F(b*r,r-d)))**(r-d),r)
                           if a+b else D(1))
                    costs.append(gauss*joint(i,j,u,v,r))
                z=min(costs)
            ans+=comb(k,u)*comb(l,v)*z
    return ans
@cache
def mode(i,p):
    z=root(raw(i,(i+1)%3,p,0),p)
    if p==2:return min(P[i].sqrt(),z)
    if p==3:return min(z,root(P[i]*mode(i,4)**4,6))
    return z
@cache
def pair(i,m):
    j,l=[r for r in I if r!=i]
    return root(raw(j,l,m,m),m)
def sensor(w,c):
    def z(i,p,t=1):return root(2*h*t)*root(D(factorial(p//2)),p)+h*t*c(i,p)
    a=b=g=D()
    for i in I:
        j,l=[t for t in I if t!=i]
        end=abs(w[i])*pair(i,2)+(abs(w[j])+abs(w[l]))*mode(j,4)*mode(l,4)
        dif=abs(w[i]-w[j]-w[l])*pair(i,2)
        mid=D()
        top=2*abs(w[i])*z(j,4)*z(l,4)
        for t,r in [(j,l),(l,j)]:
            dif+=abs(w[t])*mode(t,4)*z(r,4)
            mid+=(abs(w[i])+abs(w[t]))*z(t,4,2)*mode(r,4)
            top+=abs(w[i]-w[t])*z(t,4,2)*mode(r,4)
        a+=2*min(end,dif)**2+3*min(mid,top)**2
        within=w[i]**2*(2*P[i]+3*z(i,2,2)**2)
        cross=abs(w[j]-w[l])*P[i].sqrt()+min(abs(w[j]),abs(w[l]))*z(i,2)
        b+=within+8*min(cross,(abs(w[j])+abs(w[l]))*P[i].sqrt())**2
        g+=8*w[i]**2
    return [v*D('.001')**p/32 for p,v in enumerate((a,b,g),1)]
def run():
    tests=algebra()
    orbits=directions()
    vel=velocity()
    q=[(k+3)*h for k in K]
    W=[D(t)*(81*h-2*u)/((-u).exp()-(u-81*h).exp()) for u,t in zip(q,('-.115','-.195','-.92'))]
    lam=[a-sum(W)/2 for a in W]
    rho=[(-a*h).exp() for a in Q]
    b=[(1-x)/(q*h) for x,q in zip(rho,Q)]
    r=[(1-x*x)/(2*q*h) for x,q in zip(rho,Q)]
    v=receipt['flow']
    def c(i,p):
        if p==2:return root(D('1.171432')/n[i])
        t=v[str(p)]
        return root(D(t['nonzero'])/(1+D(t['cn'])*K[i])/n[i]/2**(p//2-1),p)
    def T(i,p):
        j,l=[r for r in I if r!=i]
        return root(2*h)*root(D(factorial(p//2)),p)*root((lam[j]*mode(l,p))**2+(lam[l]*mode(j,p))**2)
    for p in (2,3,4):
        for i in I:check(receipt['modes'][str(p)][i],mode(i,p))
    for p in (4,6,8,10):
        for i in I:check(receipt['pairs'][str(p)][i],pair(i,p//2))
    drift=read('force_review/high2')
    L=D4=V4=C6=D()
    Qstar=[]
    z=[root(2*h)*root(D(6),6)+h*c(i,6) for i in I]
    for i in I:
        j,l=[t for t in I if t!=i]
        # hatted noise split into its regression on the unweighted increment and its orthogonal part.
        val=(lam[j]*b[l]+lam[l]*b[j])**2+lam[j]**2*(r[l]-b[l]**2)+lam[l]**2*(r[j]-b[j]**2)
        Qstar.append(shown(val))
        L+=h*(lam[i]*(rho[j]+rho[l])*pair(i,2)/2)**2+h*h*P[i]*val/2
        tab=drift[str(K[i])]
        D4+=h*b[i]*min(root(D(tab[str(p)][0]),p)*T(i,6 if p==3 else 4) for p in (3,4))
        V4+=r[i]*(h*T(i,4)*c(i,4))**2
        C6+=(h*lam[i]*z[j]*z[l]*c(i,6))**2
    L=L.sqrt()
    V4=V4.sqrt()
    C6=C6.sqrt()
    def A(m,both):
        def coeff(i):
            if m==3:return c(i,6)
            return root(c(i,2)**(m-4)*c(i,4)**4,m)
        def w(i):return mode((i+1)%3,2*m)*mode((i+2)%3,2*m) if both else pair(i,m)
        return 2*h*root(sum((lam[i]*coeff(i)*w(i))**2 for i in I))
    ang=[A(m,False) for m in range(3,9)]
    mix=[A(m,True) for m in range(3,9)]
    for a,x in zip(receipt['angular'],ang):check(a,x)
    for a,x in zip(receipt['mixed'],mix):check(a,x)
    Rstar=min(min(ang)+C6,min(mix))
    total=[L,D4,V4,Rstar]
    for a,x in zip(receipt['ou_clean'],total):check(a,x)
    noise=sensor(W,c)
    for a,x in zip(receipt['sensor'],noise):check(a,x)
    M2=sum(total)**2+sum(noise)
    check(receipt['M2'],M2)
    KL=2*D('.000001329436915')**2/M2
    check(receipt['KL_lower'],KL)
    return dict(algebra=tests,orbits=orbits,velocity=vel,Q=Qstar,clean=list(map(shown,total)),
                best_order=ang.index(min(ang))+3,noise=list(map(shown,noise)),M2=shown(M2),KL=shown(KL))
if __name__=='__main__':print(json.dumps(run(),indent=1))
