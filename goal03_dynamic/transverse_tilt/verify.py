"""Replay the prices from recorded tangents, without repeating the numerical search."""
from check import F,rt,order,alpha,upper,here,c,noise,high,mixed,trace,hs,json
from math import ceil
assert __debug__
load=lambda name:json.loads((here/(name+'.json')).read_bytes())
tables={int(p):v for p,v in {**load('checked'),**load('extended')}.items()}
def check_root(p,j,r):
    # Check the characteristic polynomial above the positive eigenvalue throughout [0,1].
    a,b=trace(p,j,r,True)
    l=2*j
    k=p-l
    def det(z):
        t=(p-2)*(k*z+l)-k*l*(1-z)
        t2=k*(k-2)*z+l*(l-2)+2*k*l*z
        assert t==t2
        v=a*z+b
        return v*v-t2*v-2*k*l*(p-2)*z*(1-z)
    d=det(0)
    g=(det(1)-det(-1))/F(2)
    e=det(1)-d-g
    assert a>=0 and b>0 and d>=0 and det(1)>=0
    if e>0 and 0<-g<2*e:assert 4*d*e>=g*g
    return a,b

def replay(p,j,Y,par):
    l=2*j;k=p-l
    h,r,w=map(F,(par['h'],par['t'],par['w']))
    q,i=par['q'],par['i']
    H,beta,kappa=map(F,par['perp'])
    assert 0<r<1 and 0<w<=1 and 0<beta<1 and 0<=kappa<9 and p<q
    x0=r*Y;u0=w*x0
    coeff=c.conv(kappa)*H/50
    d=1+kappa*coeff
    e=1-coeff-F(81,800)/(1-beta)
    assert e>0
    overflow=F(81,200)*c.exc(p,H)/beta
    ratio=F(q,p)
    power=q*(j-1)-p*i
    assert power>=0
    cap=F(tables[q]['steps'][str(i)]['moment'])
    z=F(power,power+q)
    cap*=rt(z**power*(1-z)**q,p)
    m=Y-x0
    entropy=(c.mgf(h)+(c.logs(cap)+ratio*c.logs(1/m))/(ratio-1))/h
    tangent=ratio/(ratio-1)/h
    a,b=check_root(p,j,r)
    hs2,op2=noise(p)
    def diff(x,u):
        # Right minus left excluding l*e*B, with all coefficients multiplied by p.
        v=(l*(hs2+overflow)+op2*b)*rt(Y**k*x0**(l-2),p)*(k+2+(l-2)*x/x0)/p
        if k:
            v+=(k*hs2+op2*a)*rt(x0**(k-2)*u0**l,p)*(2+(k-2)*x/x0+l*u/u0)/p
            v+=k*c.R*rt(x0**(p-1),p)*(1+(p-1)*x/x0)/p
        v+=l*c.delta*(tangent*m+max(0,entropy-tangent)*(Y-x))
        v-=k*(x+9*alpha*u)+l*d*x
        return v/(l*e)
    def at(x):
        return max(diff(x,u) for u in (x,r*(2*x-x0)))
    return at,x0

def run():
    c.quartic()
    n=0
    gains={}
    for p in range(28,3,-2):
        data=tables[p]
        steps=data['steps']
        if p>14:
            a,b,y=high(p)
            assert (F(data['HS']),F(data['op']))==(a,b)
            assert F(steps['1']['moment'])>=y and F(steps['1']['gradient'])>=9*y
        else:
            assert all(steps['1'][field]==mixed[str(p)]['steps']['1'][field]
                       for field in ('moment','gradient'))
        for j in range(2,p//2+1):
            if p==28:break
            n+=1
            step=steps[str(j)]
            Y=F(steps[str(j-1)]['moment'])
            a,x=replay(p,j,Y,step['trial'])
            assert all(a(v)<9*v for v in (x,Y))
            b,_=replay(p,j,Y,step['gradient_trial'])
            other=steps[str(j-1)] if p>14 else mixed[str(p)]['steps'][str(j)]
            X=min(upper(x),F(other['moment']))
            B=min(max(b(0),b(X)),F(other['gradient']),F(steps[str(j-1)]['gradient']))
            assert B<=F(step['gradient'])
            assert min(X,B/9)<=F(step['moment'])
        if p<=14:
            assert F(steps[str(p//2)]['moment'])<=F(data['w'])**p
            last=steps[str(p//2)]
            old=mixed[str(p)]['steps'][str(p//2)]
            gains[p]={z:str(upper(F(last[z])/F(old[z]),8)) for z in ('moment','gradient')}
    return dict(transfers=n,tangents=2*n,ratios=gains)
if __name__=='__main__':print(json.dumps(run(),indent=1))
