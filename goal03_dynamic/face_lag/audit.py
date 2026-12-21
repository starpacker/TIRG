"""Independent low moments of the unsplit lag projection. Diagnostic only."""
from project import *
from decimal import Decimal as D,getcontext
getcontext().prec=96

def dec(v):return D(v.numerator)/D(v.denominator)
@cache
def ints(x):
    if not x:return D(1),D('.5')
    a=(x.exp()-1)/x
    return a,(x.exp()-a)/x

def raw_check(t,orig):
    P,n=t['x'],t['t']
    R,B,L=map(dec,rates(t))
    dx=D('.004')
    pref=ints(-2*R*dx)[0]*((L*n-sum(dec(q[order[i]])*s for i,s in t['rem'] if s>0))*dx).exp()
    Q=dx*(B+L)
    c,d=ints(Q)
    z=w=D()
    for (r,b,_),a in orig.items():
        if not a:continue
        v=pref*dec(a)*(D(r)/tr.D).exp()
        x=D(b)/tr.D
        A,H=ints(x)
        if P==n:
            z+=v*(ints(x+Q)[0]-A)/Q
            w+=v*((ints(x+Q)[0]-A)/Q-H)/Q
        else:
            z+=v*A*c
            w+=v*(H*c-A*d)
    return z,w+(P-n)*z

def tri_check(t,coeff):
    hy=int(t['kind']=='t_high')
    z=w=F()
    j=expo(rates(t)[0]*t['t'])
    a=expo(rates(t)[0])-1
    for (l,r),v in coeff.items():
        term=v*j/380
        s=l+1+hy*(r+1)
        z+=term*(1+a*F(s,21))
        w+=term*F(r+1,21)*(1+a*F(s+hy,22))
    return z,(t['x']-t['t'])*z+(1-2*hy)*w

def run():
    _,pr=configure(load('free_mean/prices'),True)
    params=load('free_mean/controls')
    orig=raw_middle()
    middle=triangle=0
    err=D()
    for t,c,e,b in blocks(pr,params):
        z=sum(sum(a) for a in c.values())/21
        w=sum((p+F(i+1,22))*x for p,a in c.items() for i,x in enumerate(a))/21
        if b:
            assert tri_check(t,b[0][0])==(z,w)
            triangle+=1
        else:
            p,r=raw_check(t,orig[t['pair'],tuple(map(tuple,t['rem'])),t['x'],t['t']])
            err=max(err,abs(dec(z)-p),abs(dec(w)-r))
            assert abs(dec(z)-p)<=dec(e) and abs(dec(w)-r)<=4*dec(e)
            middle+=1
    assert (middle,triangle)==(80,264)
    return dict(middle_decimal=middle,triangular_exact=triangle,max_abs_delta=f'{err:.8E}')
if __name__=='__main__':print(json.dumps(run(),indent=1))
