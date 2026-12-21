"""Positive part of the exact radial/transverse Hessian and an extra angular moment."""
from pathlib import Path
from fractions import Fraction as F
from functools import cache
from math import ceil,isqrt,log
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'stein_perp'))
import coupled as c
sys.path.insert(0,str(here.parent/'tilted_hs'))
import hs
assert __debug__
mixed=c.read('tilted/mixed.json')
planes=c.read('tilted/checked.json')
order=range(4,15,2)
alpha=F('.66871')
prices={int(p):F(x['steps']['1']['moment']) for p,x in mixed.items()}
def upper(x,n=26):
    unit=10**n
    return F(ceil(x*unit),unit)
def text(x,n=26):
    y=ceil(x*10**n)
    return str(y//10**n)+'.'+str(y%10**n).zfill(n)
def rt(x,p):
    assert x>=0 and p>=2
    u=10**35
    a=ceil(x*u**p)
    l,h=0,1<<((a.bit_length()+p-1)//p)
    while h-l>1:
        m=(l+h)//2
        if m**p>=a:h=m
        else:l=m
    return F(h,u)

@cache
def high(p):
    assert 16<=p<=28 and not p%2
    # ||Delta||_HS^2 <= sqrt(123)||M||_HS in the far standard Gaussian tails.
    tot=sum(u*row[p//2] for _,u,row in hs.cells(True))
    lost=rt(123**(p//2)*F(hs.M[str(p)]['M'])**p*F(hs.expneg(128,1),hs.D),2)
    H=rt(F(tot,hs.D*hs.Q**(p//2))+lost,p)+F(hs.M[str(p)]['error'])
    O=F(c.op[str(p)]['op'])
    C=H*H+(p-2)*O**2
    R=c.R
    X=(R*(p-1)+rt((R*(p-1))**2+4*p*(p-2)*C,2))/(2*p)
    Y=upper(X**(p-2)*(2*C+R*X)/(p*alpha*9))
    return upper(H),O,Y

@cache
def noise(p):
    if p>14:
        a,b,_=high(p)
        return a*a,b*b
    k=str(p)
    hs=F(planes['set4']['values'][k][0])**2
    op=min(F(c.sign[k]['op']),F(c.op[k]['op']))**2
    assert planes['set4']['c']=='0' and hs<=F(c.sign[k]['HS'])**2
    return hs,op

@cache
def forces(p):
    arr=[]
    for _,_,v,(H,beta,k) in c.candidates(p,'perp'):
        a=1+H*c.conv(k)*k/50
        b=1-H*c.conv(k)/50-F('.09')**2/(F('.08')*(1-beta))
        e=v-c.noise(p)
        assert a>0 and b>0 and e>=0
        arr.append((a,b,e,(H,beta,k)))
    return arr

@cache
def entropy(p,j):
    opts=[]
    for q,R in prices.items():
        if q<=p:continue
        r=F(q,p)
        values={1:R}
        if q in solved:
            values.update({int(i):F(w['moment']) for i,w in solved[q]['steps'].items()})
        caps=[]
        for i,v in values.items():
            a=(j-1)*q-i*p
            if a<0:continue
            h=F(a,a+q)
            caps.append((v*rt(h**a*(1-h)**q,p),i))
        cap,ix=min(caps)
        for h in map(F,['.5','.65','.8','.9','1','1.1','1.2','1.3']):
            opts.append((h,r,c.logs(cap),c.mgf(h),ix))
    return opts

def trace(p,j,t,exact):
    # Phi(r)<=b+a r from the positive part of a signed rank-two matrix.
    l=2*j;k=p-l
    a=k*(k-2+2*l)
    b=l*(l-2)
    if k==0:return 0,b
    v=8*k*l*(p-2)
    c2,c1,c0=a*a-v,2*a*b+v,b*b
    assert c2>=0 and c1*c1>=4*c2*c0
    u=c2*t*t+c1*t+c0
    if exact:
        root=F(isqrt((u*10**64)//1),10**32)
        assert root>0 and root**2<=u
    else:root=u**.5
    if exact:
        return F(a,2)+(2*c2*t+c1)/(4*root),F(b,2)+(c1*t+2*c0)/(4*root)
    return a/2+(2*c2*t+c1)/(4*root),b/2+(c1*t+2*c0)/(4*root)

def propose(p,j,Y):
    # Floating proposals are used only to pick a tangent and three rational parameters.
    l=2*j;k=p-l
    f=l/p
    y=float(Y)
    a,o=map(float,noise(p))
    E=[(float(h),float(r),float(q),float(g),e) for e,(h,r,q,g,_) in enumerate(entropy(p,j))]
    U=[(float(h),float(b),float(e),i) for i,(h,b,e,_) in enumerate(forces(p))]
    def loss(t,output=None):
        x=t*y;m=y-x
        R=x**(1-2/p)
        V=R*t**(f-1)
        b0,b1=trace(p,j,t,False)
        A=(1-f)*a+o*b0/p
        D=f*a+o*b1/p
        w=t
        if k:
            w=min(1,max(t,(A*f*x**(-2/p)/((1-f)*9*.66871))**(1/(1-f))))
        H=R*w**f
        _,slope,inter,eid=min((m/h*max(r/(r-1),g+(q-r*log(m))/(r-1)),
                              max(0,g+(q-r*log(m))/(r-1)-r/(r-1))/h,
                              m*r/(h*(r-1)),i) for h,r,q,g,i in E)
        ca=(1-f)*float(c.R)*x**(1-1/p)
        c0=A*H*2/p+ca/p+f*.15*(inter+slope*y)
        cx=(A*H*(k-2)/p+ca*(1-1/p))/x-(1-f)-f*.15*slope
        u=A*H*f/(x*w)-(1-f)*9*.66871
        if u<=0:c0-=u*x*t;cx+=2*u*t
        else:cx+=u
        def score(v):
            h,b,e,idx=v
            d=(D+e*f)*V
            off=c0+d*(k+2)/p
            grad=cx+d*(l-2)/(p*x)-f*h
            return ((off+max(0,grad*output))/(f*b) if output is not None
                    else off+(grad-f*b*9)*x)
        opt=min(U,key=score)
        return score(opt),eid,opt[-1],w
    lo=0.;hi=.99998
    for _ in range(31):
        t=(lo+hi)/2
        if loss(t)[0]>0:lo=t
        else:hi=t
    def row(t,output=None):
        val,ide,idf,w=loss(float(t),output)
        return val,(t,ide,idf,F(ceil(w*10**10),10**10))
    return row,F(ceil(hi*10**8)+1,10**8)

def line(p,j,y,params):
    # Returns b0+b1*x >= f*b*B_{j-1}, uniformly for 0<=x<=y.
    t,idE,idF,w=params
    assert 0<t<1 and 0<w<=1
    x=t*y
    m=y-x
    l=2*j;k=p-l;f=F(l,p)
    a,o=noise(p)
    b0,b1=trace(p,j,t,True)
    A=(1-f)*a+o*b0/p
    h,r,Q,g,ix=entropy(p,j)[idE]
    d,b,e,par=forces(p)[idF]
    D=f*(a+e)+o*b1/p
    mu=r/(r-1)
    slope=max(F(),(g+(Q+r*c.logs(1/m))/(r-1)-mu)/h)
    inter=m*mu/h
    H=A*rt(x**(p-2)*w**l,p)
    V=D*rt(y**k*x**(l-2),p)
    R=(1-f)*c.R*rt(x**(p-1),p)
    const=(2*H+(k+2)*V+R)/p+f*c.delta*(inter+slope*y)
    grad=((k-2)*H+(l-2)*V+(p-1)*R)/(p*x)-(1-f)-f*(d+c.delta*slope)
    u=H*f/(x*w)-(1-f)*9*alpha
    if u<=0:
        const-=u*x*t
        grad+=2*u*t
    else:grad+=u
    assert const>0 and (k>=2 or H==0)
    return const/(f*b),grad/(f*b),dict(t=str(t),w=str(w),q=int(p*r),i=ix,h=str(h),
                             perp=list(map(str,par)))

solved={}
def run():
    c.quartic()
    for p in range(16,29,2):
        prices[p]=high(p)[2]
    for p in range(26,3,-2):
        old=mixed.get(str(p))
        steps={'1':({k:old['steps']['1'][k] for k in ('moment','gradient')} if old
                    else dict(moment=text(prices[p]),gradient=text(9*prices[p])))}
        Y=F(steps['1']['moment'])
        for j in range(2,p//2+1):
            source=old['steps'][str(j)] if old else steps[str(j-1)]
            row,t=propose(p,j,Y)
            _,par=row(t)
            a,b,tag=line(p,j,Y,par)
            if a+(b-9)*Y*t>=0:
                assert not old
                break
            X=min(upper(Y*t),F(source['moment']))
            _,pp=min(row(X/Y*F(k,25),float(X)) for k in range(1,26))
            a,b,trial=line(p,j,Y,pp)
            B=min(upper(a+max(F(),b*X)),F(source['gradient']),F(steps[str(j-1)]['gradient']))
            X=min(X,upper(B/9))
            steps[str(j)]=dict(moment=text(X),gradient=text(B),trial=tag,gradient_trial=trial)
            Y=X
        solved[p]=dict(s=old['s'],steps=steps,w=text(rt(Y,p)),before=old['w']) if old else dict(steps=steps)
    return {p:solved[p] for p in order}
def extended():
    assert solved
    rows={}
    for p in range(16,29,2):
        a,o,y=high(p)
        steps=solved[p]['steps'] if p<28 else {'1':dict(moment=text(y),gradient=text(9*y))}
        rows[p]=dict(HS=str(a),op=str(o),steps=steps)
    return rows
if __name__=='__main__':
    ans=run()
    print(json.dumps(extended() if '--extended' in sys.argv else ans,indent=1))
