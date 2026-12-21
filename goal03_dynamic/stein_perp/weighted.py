"""Retain a gradient slot in the new angular mixed-moment recurrence."""
from coupled import *

def choose(p,j,Y,X,rad,perp,env):
    y,x=float(Y),float(X)
    f=2*j/p
    a=1-2/p
    b=1-1/p
    e=f-2/p
    L=[(float(A),float(B),float(C),row) for row in rad for A,B,C,_ in (row,)]
    U=[]
    for row in perp:
        B,_,C,(H,beta,k)=row
        A=1+H/50*conv(k)*k
        U.append((float(A),float((B-A)/9),float(C),row))
    V=[(float(h),float(r),log(float(Q)),float(g),row) for row in env for h,r,Q,g in (row,)]
    best=None
    for n in list(range(1,40,2))+[40]:
        z=x*n/40
        m=y-z
        _,(h,r,q,gg,er)=min((max(t/(t-1),G+(c-t*log(m))/(t-1))/l,v) for v in V
                            for l,t,c,G,_ in (v,))
        v=r/(r-1)
        slope=max(0,(gg+(q-r*log(m))/(r-1)-v)/h)
        A,B,C,ar=min(L,key=lambda line:line[2]*z**a-line[0]*z-line[1]*z*z/y)
        bare=(1-f)*(C*z**a+float(R)*z**b-A*z-B*z*z/y)+f*.15*m*(slope+v/h)
        D,E,T,br=min(U,key=lambda line:(bare+f*(line[2]*y**(1-f)*z**e-line[0]*z))/line[1])
        cost=bare+f*(T*y**(1-f)*z**e-D*z)
        derivative=((1-f)*(a*C*z**(a-1)+b*float(R)*z**(b-1)-A-2*B*z/y)
                    + f*(e*T*y**(1-f)*z**(e-1)-D-.15*slope))
        value=(cost+max(-z*derivative,(x-z)*derivative))/(f*E)
        if best is None or value<best[0]:best=(value,(F(n,40),ar,br,er))
    return best[1]


def certify_gradient(p,j,Y,X,rad,perp,env):
    t,(a,b,C,angle),(U,_,D,var),(h,r,Q,g)=choose(p,j,Y,X,rad,perp,env)
    H,beta,k=var
    A=1+H/50*conv(k)*k
    c=(U-A)/9
    f=F(2*j,p)
    z=t*X
    m=Y-z
    assert m>0 and z>0 and c>0
    v=r/(r-1)
    slope=max(0,(g+(logs(Q)+r*logs(1/m))/(r-1)-v)/h)
    def at(x):
        # Upper tangent of each concave function on [0,X].
        def touch(e):return (1-F(e,p)+F(e,p)*x/z)*up(z**e,p)
        first=C*touch(p-2)+R*touch(p-1)-a*x-b*z*(2*x-z)/Y
        second=D*up(Y**(p-2*j),p)*touch(2*j-2)-A*x+delta*(slope*(Y-x)+v*m/h)
        return ((1-f)*first+f*second)/(f*c)
    answer=max(at(0),at(X))
    assert answer>0
    return dict(bound=show(answer),ratio=str(t),radial=list(map(str,angle)),
                nonzero=list(map(str,var)),q=int(p*r),h=str(h))


def run_weighted():
    quartic()
    src=read('stein_perp/checked.json')
    prices={int(p):F(t['0']['upper'])/9 for p,t in base.items()}
    prices.update({int(p):F(t['R']) for p,t in src['extended'].items()})
    out={}
    for p in range(4,15,2):
        rad=list(candidates(p,'radial'))
        perp=list(candidates(p,'perp'))
        Y=prices[p]
        rec={}
        for j in range(2,p//2+1):
            X=F(src['bounds'][str(p)]['steps'][str(j)]['value'])
            rec[j-1]=certify_gradient(p,j,Y,X,rad,perp,envelope(p,j,prices))
            Y=X
        out[p]=rec
    return out

if __name__=='__main__':print(json.dumps(run_weighted(),indent=1))
