"""Independent deterministic proof of the action-cell deductions using rational edges."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
edges=[F(i,10**6) for i in [500,550,600,625,675,725,784,875,961,1120,1296,1450]]
flat=(195,410,720,1030,1500,1000,3370,3490,8000,6800,19900)
terminal=(380,830,1280,1810,2500,3200,4800,6150,10100,6800,20900)
a,b=F(35,10**5),F(18,10**4)
tau=F(18,25)
e=F(1,200)
h=F(99,10**5)
H=F(44,25)
rates={F(i,10**6):F(j,1000) for i,j in [(625,370),(784,400),(961,450),(1296,500),(1450,550)]}
one=F(1)
def root(x,up=True):
    n=10**16
    v=isqrt(x.numerator*n*n//x.denominator)
    return F(v+int(up),n)
def pos(x):return max(F(0),x)
@lru_cache(None)
def D(x):return 5*x*x/(5-2*x*x)
@lru_cache(None)
def coeff(u,v,t,g,tilt):
    add=e if tilt else F(0)
    z=pos(v*v+v+add-g)
    hm=pos(1-u*u-g)
    hp=max(hm,1+v+add-2*g)
    dp=16*g-4*pos(1+v+add-2*g)
    # Untilted low branch, use the exact vertex of x-2x^2.
    mid=max(u,min(v,F(1,4)))
    dm=dp if tilt else 16*g-4*pos(1+mid-2*mid*mid-2*g)
    assert min(dp,dm)>0
    if tilt:assert v<=F(1,2) and dp>=F(57,20) and 1-v*v>g
    var=min(16*(3-u*u)**3/243,8*(1+v*v)*v*v+8*t*(1+2*v*v/3))
    curv=min(one,(1-u*u)**2/(1-8*t))
    return z,hp,hm,dp,dm,root(var),curv
def global_upper(u,v,t,g):
    # Independent elimination: maximize T p - (T-a)_+^2/(4b) directly over [0,t].
    z,j,k,d,_,c,y=coeff(u,v,t,g,True)
    M=F(6,10000)
    alpha=F(31,20); beta=F(81,40)
    quadratic=((c+alpha*j)**2+(c+alpha*k)**2+4*z*y)/d
    gate=beta*(j*j+k*k+(j+k)*c/alpha)/d
    cross=2*z*j*root(F(2))/d
    r=root(t)
    fixed=pos(gate-2)*M*M/2+cross*M*r/2
    p=v*v+2*z*z/d+t*pos(quadratic-tau)+cross*M/(2*r)
    at=min(t,a+2*b*p)
    direct=fixed+at*p-pos(at-a)**2/(4*b)-a*D(u)-b*D(u)**2
    # Near u=0 the direct estimate destroys the exact O(u^4) cancellation.
    # t<a is dominated by t=a, since the true slope is nonnegative.
    # Then keep t in [a,tmax], use t(p-D)<=max(a delta,tmax delta).
    delta=p-v*v-D(u)+u*u
    young=fixed+max(a*delta,t*delta)-b*pos(D(u)-(t-a)/(2*b))**2
    return min(direct,young)
def local_lower(u,v,l,t,g,tilt,final):
    z,j,k,dp,dm,c,y=coeff(u,v,t,g,tilt)
    st=root(2*t)
    M=F(1,5000)
    q=root((F(31,20)*t)**2+F(81,40)*M*M/2)
    debit=((c*t+j*q)**2+2*t*z*z+4*z*y*t*t+2*z*j*st*M)/dp+(c*t+k*q)**2/dm
    # Minimize the uncompleted quadratic form after replacing D and u² separately.
    active=min(t,max(l,(a+2*b*v*v)/(1+4*b*tau)))
    direct=a*D(u)+b*D(u)**2+(active-a)**2/(4*b)+tau*active**2-v*v*active
    # Complement by conjugacy of the square on intervals.
    xr=max(F(0),D(u)-(t-a)/(2*b),(l-a)/(2*b)-D(v))
    dual=b*xr*xr+l*(D(u)-u*u)+tau*l*l
    slack=max(direct,dual)-debit
    if final and tilt:
        p=root(F(3,10),False)
        err=root(F(2))*t*(1-u*u)+4*v*t*st/3+2*t*(st+t)+(F(1571,1000)*st+2*t)**3/6+M+2*(j+k)*q/dp
        slack+=h*pos((u*root(3*l/2,False)-H*h)*p-err)*p
    return slack
def global_test():
    for t,g in rates.items():
        todo=[(F(0),F(1,2))]
        n=0;area=F(0)
        while todo:
            x,y=todo.pop()
            upper=global_upper(x,y,t,g)
            if upper<=0:
                area+=y-x;n+=1
            else:
                assert y-x>F(1,2**23),(float(t),float(x),float(y),float(upper))
                m=(x+y)/2
                todo.extend([(x,m),(m,y)])
        assert area==F(1,2)
        print('full action interval',t,g,n,flush=True)
def local_test():
    for i,(l,t) in enumerate(zip(edges,edges[1:])):
        g=next(g for cap,g in rates.items() if cap>=t)
        results=[]
        for last,goal in [(False,flat[i]),(True,terminal[i])]:
            # Split high and low heat strata, over both denominator choices as required.
            half=F(1,2)
            boxes=[(F(0),half,True),(half,F(1),False)]
            if not last:boxes.append((F(0),half,False))
            todo=[(x,y,l,t,tilt) for x,y,tilt in boxes]
            area=F(0);n=0;smallest=F(1)
            while todo:
                u,v,x,y,s=todo.pop()
                z=local_lower(u,v,x,y,g,s,last)-F(goal,10**9)
                if z>=0:
                    area+=(v-u)*(y-x);n+=1;smallest=min(smallest,z)
                    continue
                assert v-u>F(1,2**25) and y-x>F(1,10**15)
                if (v-u)*(t-l)*11>y-x:
                    m=(u+v)/2
                    todo.extend([(u,m,x,y,s),(m,v,x,y,s)])
                else:
                    m=(x+y)/2
                    todo.extend([(u,v,x,m,s),(u,v,m,y,s)])
            assert area==len(boxes)*(t-l)/2
            results.append((n,float(smallest)))
        print('bins',l,t,'budget',flat[i],terminal[i],'leaves and lower edge margins',results,flush=True)
if __name__=='__main__':
    assert __debug__
    global_test()
    local_test()
