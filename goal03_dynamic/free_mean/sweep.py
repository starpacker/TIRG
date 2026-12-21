"""Keep the derivative Gram invariant under constant translation of the midpoint."""
from pathlib import Path
import sys,json
from fractions import Fraction as F
from functools import cache
from itertools import product
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/x) for x in ('tilted','burn_stein')]
import planes as q
import diagonal as gram
assert __debug__
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def weights():
    assert gram.verify()['margin']==str(q.tr.alpha)
    points=list(product(range(-6,7),repeat=3))
    dirs=[d for d in points if dot(d,d)==2]
    return [(9*dot(i,i),sum(gram.W[abs(dot(i,d))] for d in dirs)/12)
            for i in points if dot(i,i)<=36]
spectrum=weights()
@cache
def schur(r):
    assert r>=1 and all(w<r for k,w in spectrum)
    return max(w/(k*(r-w)) for k,w in spectrum if 0<k<=81)
def choices():
    # rho = additional multiplier of s^4 in the lower bound. Paid at order p+2.
    return [(F(t),v,F(b),l,F(r),F(y)) for t,v,b,l,r in [
      ('.6',48,'.15',8,'1'),('.5',47,'.17',10,'1'),('.6',48,'.23',11,'1'),
      ('.8',50,'.26',12,'1'),('.6',48,'.15',12,'1.3'),('.6',48,'.105',10,'1')]
      for y in ['0','.025','.085']]
@cache
def params(j):
    T,v,b,L,r,rho=choices()[j]
    c=1/(2+6/(1+24*rho)+T/b)
    a=1-F('.33129')*r-b-2*schur(r)*L*c**2
    assert a>0
    risk=q.tail(T,F(v))
    return a,c,L,risk,rho
@cache
def noise(j,p):
    a,c,L,risk,rho=params(j)
    return q.hs.bound2(p,c,L,risk)**2
def cost(j,p):
    a,c,L,risk,rho=params(j)
    return a,c,L,risk,noise(j,p)
def search(p):
    best={}
    from math import log,sqrt
    for j in range(len(choices())):
        al,c,L,risk,rho=params(j)
        if p==14 and rho:continue
        a=float(noise(j,p))
        h=2/p;g=1-h
        R=float(q.tr.R)
        paid=float(rho*extra(p))
        C=float(c*L/9)
        for l in (2,3,4,5,6,8,10,12,14,16,18,20,24,28,32,40,48,54,62,70,84,100,126,158):
            t=l/10
            b=float(q.matrix(p,c,L,risk,F(l,10)))
            for z in [0.]+[10**(i/15) for i in range(-37,30)]:
                D=a*(1+C*z)**g+b*(1+t*z)**g
                d=1+float(al)*z
                x=(R+sqrt(R*R+4*d*D))/(2*d)
                if paid:
                    lo=x;hi=max(x*2,1.5)
                    for _ in range(22):
                        m=(lo+hi)/2
                        if (d*m*m-R*m-D)*m**(p-2)>paid:hi=m
                        else:lo=m
                    x=hi
                v=a*(1+C*z)**(-h)
                w=b*(1+t*z)**(-h)
                A=1-g*(v+w)/x**2-(1-1/p)*R/x
                B=float(al)-g*(v*C+w*t)/x**2
                if min(A,B)<1e-7:continue
                H=h*x**(p-2)*D+R*x**(p-1)/p+paid
                u,v=log(A/H),log(B/H)
                for i in range(21):
                    s=u+(v-u)*i/20
                    if i not in best or s>best[i][0]:best[i]=s,j,l,round(x*10**10),round(z*10**10)
    return sorted(set(r[1:] for r in best.values()))
old=q.read('tilted/checked')
def extra(p):
    if p==14:return F()
    return min(F(v[3]) for v in old[str(p+2)]['rows'])
def evaluate(p,j,l,k,u):
    alpha,c,L,risk,rho=params(j)
    assert not rho or p<14
    x=F(k,10**10);z=F(u,10**10);t=F(l,10)
    C=c*L/9
    a=noise(j,p)
    b=q.matrix(p,c,L,risk,t)
    h=F(2,p);g=1-h
    f=lambda y:q.up((1+y*z)**(p-2),p)
    v=a*f(C)/(1+C*z);w=b*f(t)/(1+t*z)
    A=1-g*(v+w)/x**2-(1-F(1,p))*q.tr.R/x
    B=alpha-g*(C*v+t*w)/x**2
    assert min(A,B,x)>0 and z>=0
    D=h*x**(p-2)*(v*(1+C*z)+w*(1+t*z))+q.tr.R*x**(p-1)/p+rho*extra(p)
    return [j,l,k,str(q.cut(D/A,36)),str(q.cut(D/B,36))]
def run():
    if '--propose' in sys.argv:return {p:search(p) for p in range(4,16,2)}
    data={}
    for k,anchors in q.read('free_mean/params').items():
        p=int(k)
        rows=[evaluate(p,*a) for a in anchors]
        info={}
        for label,i in [('s',3),('J',4)]:
            item=min(rows,key=lambda r:F(r[i]))
            before=min(F(x[i]) for x in old[k]['rows'])
            info[label]=dict(before=q.text(q.up(before,p)),after=q.text(q.up(F(item[i]),p)),j=item[0])
        data[k]=dict(rows=rows,summary=info)
    return data
if __name__=='__main__':print(json.dumps(run(),indent=1))
