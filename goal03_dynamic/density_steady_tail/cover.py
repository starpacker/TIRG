"""Static cost polynomial for posterior calls. All acceptance tests exact rational."""
from pathlib import Path
from fractions import Fraction as F
from math import comb, ceil, factorial as fac
from functools import cache
import json,sys
here=Path(__file__).resolve().parent
base=here.parent
for folder in ['density_tail_transport','density_hodge_second']:
    sys.path.insert(0,str(base/folder))
from charge import trial,heat,display,up
import four
def read(tag):
    return json.loads((base/('density_'+tag+'.json')).read_bytes())
def loadc(n):
    return list(map(F,n.split()))
proposals={
'.36':('.24 4.3 2.04 .79 .47349',
       '.01062169 .00775261 -.22454408 .09142063 1.37781239 -1.49145841 .47226508'),
'.38':('.21544 4.164 2.127 .808 .38512',
       '.01263250 .01586937 -.26612829 -.01231134 1.58834381 -1.57526039 .44158137'),
'.40':('.19404 4.211 2.232 .889 .32613',
       '.01277652 .01738107 -.26619566 -.04029097 1.55803895 -1.50201940 .39886131'),
'.44':('.16472 3.966 2.399 .724 .26359',
       '.01221610 .02035986 -.24856333 -.08608354 1.45953161 -1.34379235 .33653416')
}
@cache
def rates():
    old=read('tail_visible/checked')
    assert F(read('prefix/flux')['mean'])<=F('1.054842')
    return F(old['residual']['A']),F(old['residual']['X']),p4()
def p4():
    _,B,N=four.load('P')
    u=[up(F(k)) for k in read('hodge_second/checked')['P']['by_norm_square']]
    x=four.transfer(B,u)
    y=[sum(a*b for a,b in zip(x,four.transfer(B,[F()]*j+[F(1)]+[F()]*(16-j))))
       for j in range(17)]
    z=[F()]*17
    for m,a in enumerate(u):
        for n,b in enumerate(u):
            for r in range(min(m,n)+1):
                j=m+n-2*r
                z[j]+=a*b*comb(m,r)*comb(n,r)*fac(r)*up(F(fac(j),fac(m)*fac(n)))
    t=[min(a,b)for a,b in zip(y,z)]
    sys.path.insert(0,str(base/'density_fisher_p'))
    try:
        from measure import center
        gs=center()
    finally:sys.path.pop(0)
    return sum(a*b for a,b in zip(gs,t))+F(read('hist_radius/357')['error'])*up(sum(b*b for b in t[1:]))
@cache
def moments():
    sigma=F(read('mark_center/mass_checked')['sigma'])
    net=read('tail_visible/network')
    mu=[[F(1)]*2,[F()]*2]+[list(map(F,net[str(d)]['central'])) for d in range(2,7)]
    return sigma,mu

def good(b,depth=0):
    # Homogeneous Bernstein numerator on [0,1]. Integer rescaling by 64 per bisection.
    if min(b)>=0:return True
    if min(b[0],b[-1])<0 or depth>=30:return False
    l=[];r=[]
    for d in range(7):
        l.append(b[0]<<(6-d));r.append(b[-1]<<(6-d))
        b=[a+c for a,c in zip(b,b[1:])]
    return good(l,depth+1) and good(r[::-1],depth+1)
def ray(P,z,p=F(),h=F(),L=F(1)):
    # W=z+t, t>=0. Test P(W)-[p*t+h]-(p*t+h)^2/(4L)>=0
    n,d=z.numerator,z.denominator
    scale=10**9
    q=[int(a*scale)for a in P]
    assert all(a*scale==b for a,b in zip(P,q))
    b=[sum(comb(i,j)*q[i]*n**(i-j)*d**(6-i+j)for i in range(j,7))for j in range(7)]
    v=scale*d**6
    for i,a in enumerate([h+h*h/(4*L),p+p*h/(2*L),p*p/(4*L)]):
        b[i]-=ceil(v*a)
    return good([a*(60//comb(6,j))for j,a in enumerate(b)])
def cover(c,witness=None):
    ss,pp=proposals[c]
    k,j,l,e,L=loadc(ss)
    P=loadc(pp)
    P[0]+=F('.00018')
    P[6]+=F('.00018')
    assert min(k,j,L)>0 and l>1
    m=F('1.054842')
    assert ray(P,-m)
    r=F(c)
    @cache
    def line(s):
        H=s*l/(l-s)
        v=float(H)*2
        for _ in range(50):
            yy=(v/(2*float(k)))**(1/3);uu=(2*v/(3*float(j)))**.5
            w=(v/(.003*float(e)))**.4
            for _ in range(3):w=(v/(.003*float(e)*(1.604842+w)**.5))**.5
            xx=(1.604842+w)**.5;v=float(H)*(xx+yy+uu)
        x,y,u=[F(max(1,ceil(10**11*t)),10**11) for t in (xx,yy,uu)]
        p,b,d=[H*(x+y+u)/t for t in (x,y,u)]
        return p,b*b/(4*k)+4*d**3/(27*j*j)
    def node(a,b,depth=0):
        t=trial(r,(a+b)/2)
        G=heat(r,t)
        for s in (a,b):
            if not s:continue
            p,d=line(s)
            p=F(ceil(p*10**15),10**12)
            w=F(ceil((d+G-s*125*t*t)*10**15),10**12)
            z=max(-m,-m-w/p)
            if not ray(P,z,p,p*(m+z)+w,L):
                assert depth<35,(c,float(s),float(z))
                mid=(a+b)/2
                return node(a,mid,depth+1)+node(mid,b,depth+1)
        if not a:
            # Use the same supporting t even at zero slope.
            d=F(ceil(G*10**15),10**12)
            if not ray(P,-m,F(),d,L):
                assert depth<35
                mid=(a+b)/2
                return node(a,mid,depth+1)+node(mid,b,depth+1)
        if witness is not None:witness(a,b,t,line,P,L)
        return 1
    n=node(F(),F(1))
    sig,mu=moments()
    D,X,Y=rates()
    cond=(sum(a*rr[int(a>=0)] for a,rr in zip(P,mu))+sig**2*L)/1000
    fees={'U':cond,'P':k*Y,'A':l*D,'X':j*X}
    rate=sum(fees.values())
    J=F(read('tail_visible/checked')[c]['JS_factor'])
    out=dict(JS=display(J),P4=display(Y),tail_rate=display(rate),tail=display(rate*F('.016')),
             max_rate_at_B=display((F('0.0000507307')/F('.016')-rate)/J,False),
             fees={k:display(v)for k,v in fees.items()})
    print(c,n,out,flush=True)
    return out
if __name__=='__main__':
    rows={k:cover(k)for k in proposals if len(sys.argv)==1 or k in sys.argv or '--write'in sys.argv}
    if '--write'in sys.argv:
        with (here/'checked.json').open('x')as f:json.dump(rows,f,indent=1);f.write('\n')
    elif len(sys.argv)==1:assert rows==json.loads((here/'checked.json').read_bytes())
