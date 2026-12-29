"""Rigorous rational certificate. No paths, data, or fits."""
from fractions import Fraction as F
from math import isqrt,gcd
from collections import defaultdict
from functools import cmp_to_key
N=10**25
def down(x):return F(isqrt(x*N*N//1),N)
def up(x):
    y=down(x)
    return y if y*y==x else y+F(1,N)
def add(x,y):return tuple(a+b for a,b in zip(x,y))
def neg(x):return tuple(-a for a in x)
def sub(x,y):return add(x,neg(y))
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def sq(x):return dot(x,x)
def cross(u,v):return u[0]*v[1]-u[1]*v[0]
def normal(x):
    d=gcd(*x)
    return -x[1]//d,x[0]//d
def half(x):return int(x[1]<0 or (x[1]==0 and x[0]<0))
def cmp(x,y):return half(x)-half(y) or cross(y,x)
def planar(c):
    a=(1,0)
    p,m=add(c,a),sub(c,a)
    modes=[p,m,neg(p),neg(m),c,neg(c),a,neg(a)]
    dirs=sorted(set(normal(sub(x,y)) for x in modes for y in modes if x!=y),key=cmp_to_key(cmp))
    out=defaultdict(lambda:[0,0])
    for u,v in zip(dirs,dirs[1:]+dirs[:1]):
        assert cross(u,v)>0
        r=add(u,v)
        order=sorted(range(8),key=lambda i:dot(modes[i],r))
        I=[0]*8
        for i,j in zip(order,order[1:]):
            I[i]=1
            d=sub(modes[j],modes[i])
            assert dot(d,r)>0 and dot(d,u)>=0 and dot(d,v)>=0
            # h = (d_x sin - d_y cos)|_u^v / 2
            lo=hi=0
            for z,s in [(u,-1),(v,1)]:
                t=F(s*cross(d,z),2)
                lo+=min(t/down(sq(z)),t/up(sq(z)))
                hi+=max(t/down(sq(z)),t/up(sq(z)))
            assert hi>=lo>0
            D=tuple(I[l]*(I[f]-I[g]) for l,(f,g) in enumerate([(4,6),(4,7),(5,7),(5,6)]))
            if not any(D):continue
            key=(tuple(I[:4]),D)
            out[key][0]+=lo;out[key][1]+=hi
    for l in range(4):
        for sig in [-1,1]:
            L=sum(t[0] for (_,D),t in out.items() if D[l]==sig)
            U=sum(t[1] for (_,D),t in out.items() if D[l]==sig)
            v=(m,p,m,p)[l]
            assert L<=(down(sq(v))+sig*(down(5)-1))/2+F(1,10**20)
            assert U>=(down(sq(v))+sig*(down(5)-1))/2-F(1,10**20)
    assert 2*max(up(sq(p)),up(sq(m)))+up(sq(c))<12
    return out
Z=F('21.8')
Q4=730
kk=F(1,18)-F('0.0972')*15/108
assert 720+3*F('4.19')*Z-kk*720**2/Z < -5
assert 2*kk*720>Z
L=F(7,5)
A=(L+1/L)/2
B=(1+1/L)*Z/96+(F(Q4,36)+F('.3888')*Z)/(128*L)
def score(rho):
    return 1/(A+B*rho)
def part(I,D,s,weight):
    y=[f*x for f,x in zip(I,s)]
    Y=sq(y)
    z=[i*b*f for i,b,f in zip(D,y,[weight,1,weight,1])]
    Z2=sq(z)
    if Y*Z2==0:return F(0),F(0),F(0),F(0)
    # Here s has norm sqrt(2), so the matrix includes 1/2.
    t=dot(y,z)
    lo=down(Y*Z2)
    hi=up(Y*Z2)
    pos=max(0,(t+lo)/4)
    negv=max(0,(hi-t)/4)
    def rho(sig):
        # Unit eigenvector proportional to z +/- sqrt(Z2/Y)y
        if t*t==Y*Z2 and sig*t<0:return 1
        r0,r1=down(Z2/Y),up(Z2/Y)
        top=sum(max(abs(a+sig*r0*b),abs(a+sig*r1*b)) for a,b in zip(z,y))**2
        bot=2*Z2+2*min(sig*r0*t,sig*r1*t)
        assert bot>0
        return min(F(sum(I)),top/bot)
    return pos*score(rho(1)),negv,negv*(1-score(rho(-1))),negv*score(rho(-1))
def run(c,weight,n,margin):
    s=planar(c)
    low=[];nmax=[];res=[]
    # upper perturbation weight = sum over all retained blocks
    wg=sum(h[1] for h in s.values())
    for i in range(n+1):
        r=F(i,n)
        vec=((1-r*r)/(1+r*r),2*r/(1+r*r))*2
        assert sq(vec)==2
        pos=negv=err=0
        for (I,D),(l,h) in s.items():
            a,b,d,_=part(I,D,vec,weight)
            pos+=a*l
            negv+=b*h
            err+=d*h
        low.append(pos-negv)
        nmax.append(negv)
        res.append(err)
    delta=wg/(n*n)
    bound=min(low)-delta
    print("camera",c,"plus/minus",weight,"masks",len(s),"grid",n+1,
          "lower *1e6",bound*10**6//1, "max geom charge",float(wg),"max vertex negative",float(max(nmax)),"max vertex filter",float(max(res)),flush=True)
    assert bound>margin
    assert max(res)+delta < F('.58')
    assert max(nmax)+delta < F('1.13')
for c,r,h,g in [((1,2),F(31,43),F('.155'),F('.112')),((2,1),F(25,49),F('.144'),F('.035'))]:
    run(c,1,32,h)
    run(c,r,32,g)
print("PASS sharper score constants and full c+a,c-a angular certificate for every low-power ratio")

for margin,cap in [('.155','.009'),('.144','.0078'),('.112','.0048'),('.035','.0005')]:
    m,h=map(F,(margin,cap))
    assert h+2*up(h*F('.59')) < m
print("PASS sufficient clamped negative budget caps")
