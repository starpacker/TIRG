"""Independent deterministic audit, no imports of feedback code.
Integrate a convex chord on each constant-input interval exactly.
"""
from pathlib import Path
from itertools import product
from math import factorial,ceil,prod,comb
from fractions import Fraction as F
from functools import cache
import json
assert __debug__
parent=Path(__file__).resolve().parent.parent
def read(path):return json.loads((parent/(path+'.json')).read_bytes())
def rat(a):return F(str(a))
def text(x):
    a=ceil(x*10**15)
    return '%d.%015d'%(a//10**15,a%10**15)
ten=10**26
def rnd(x):return F(ceil(x*ten),ten)
def root(x,n=2):
    assert x>=0 and n>0
    a,b=-1,ten
    while F(b,ten)**n<x:b*=2
    while b>a+1:
        j=(a+b)//2
        if F(j,ten)**n>=x:b=j
        else:a=j
    return F(b,ten)
def exphi(x):
    assert 0<=x<=1
    return rnd(sum(x**j/factorial(j) for j in range(17))+2*x**17/factorial(17))
fbase=read('feedback/cost')
ctrl=read('feedback/control')
coeff=read('feedback/params')
N2=rat(read('channel/rescale')['full']['upper'])
T=rat(read('force_cv/checked')['norm_upper'])
u={p:rat(read('feedback/flow_moments')['cost'][str(p)]['upper']) for p in (4,6)}
u[2]=root(N2)
rows=read('sensor_row/price')
rows2=read('sensor_row/improve')
shell=read('six_defect/shell')
Q=[9*sum(a*a for a in v) for v in product(range(-3,4),repeat=3) if sum(a*a for a in v)<=9]
assert len(Q)==123
f={int(k):F(2,Q.count(int(k))) for k in shell}
m={int(k):rat(v['upper']) for k,v in shell.items()}
assert f=={9:F(1,3),18:F(1,6),45:F(1,12)}
for s in 'AB':
    seen=[9*sum(x*x for x in k) for k in rows[s]['visible']]
    assert len(seen)==6 and all(seen.count(k)==2 for k in f)
OU2=sum(f[k]*m[k] for k in f)
J=F(2,125)
M=500
c=F('.008')*M/F('.9514')-1
assert c>0

# Maximize over T after translation of the cross term.
@cache
def rho(i):
    h=F(i,100)
    return root(h*h*N2+sum(m[k]*max(0,(f[k]-h)**2-h*h) for k in f))
@cache
def price(y):
    vals=[]
    for i in range(34):
        h=F(i,100)
        a=F(1,3)-2*h if y is None else 2*y*(1-h)-1
        b=rho(i)*(2 if y is None else 2*y)
        points=[0,T]
        if a<0 and 0<=-b/(2*a)<=T:points.append(-b/(2*a))
        vals.append(max(b*x+a*x*x for x in points))
    leading=OU2 if y is None else OU2+(N2-OU2)*(1-y)**2
    return leading+min(vals)
assert OU2<=rat(fbase['visible_U']) and price(None)<=rat(fbase['visible'])

block=read('stein_diss/block')
extended=read('grad_y_ext/extend')
perp=read('stein_perp/checked')['bounds']
higher=read('stein_leg/terms')['transfer']
@cache
def field(p):
    s=str(p)
    a=rat((block if s in block else higher)[s]['root']['upper'])
    if p<=14:
        w=min(rat(perp[s]['new']),root(rat(perp[s]['steps'][str(p//2)]['value']),p))
    else:
        w=min(root(rat(extended[s]['steps'][str(p//2)]['moment']['value']),p),
              root(rat(higher[s]['0']['upper'])/9,p))
    v=sum(1/(rat('2.974')+k) for k in Q)
    # Noncentral Gaussian powers by Stein recursion.
    L=[1,F('.824')]
    for j in range(2,p+1):L.append(F('.824')*L[-1]+(j-1)*v*L[-2])
    return root(L[p],p)+a+root(122,4)*w

def audit_coeff(s):
    geom=rat(rows[s]['geom'])
    assert geom**2>=rat('4.152' if s=='A' else '3.898')
    def interp(a,b,r):
        w=(1/r-F(1,b))/(F(1,a)-F(1,b))
        assert 0<=w<=1
        return root(u[a]**w.numerator*u[b]**(w.denominator-w.numerator),w.denominator)
    def slope(p):
        L=min(rat(G[s]['price'][str(p)]['upper']) for G in [rows,rows2])
        q=F(2*p,p-2)
        assert F(1,p)+1/q==F(1,2)
        return L*interp(2,4,q)
    def second(p):
        q=F(4*p,p-2)
        assert F(1,p)+2/q==F(1,2)
        return field(p)*interp(4,6,q)**2
    L,p=min((slope(p),p) for p in range(4,13,2))
    A,r=min((second(p),p) for p in range(6,25,2))
    C=geom*(root(123,4)*A+F('3.24')*u[4]**2)
    D=F(2,3)*geom*root(123)*u[6]**3
    x=F('.3')*M-F('95.324')
    prob=1/sum(x**j/factorial(j) for j in range(160))
    assert x>0 and F('.3')*M>2
    E=F('.36')*root(11*M)*root(prob,4)*u[4]
    G=F('3.24')*root(11)*root(prob,6)*u[6]**2
    original={k:rat(v) for k,v in fbase['prices'][s].items()}
    own=dict(linear=L,quadratic=C,cubic=D,tail1=E,tail2=G,X=field(6))
    for k in own:assert own[k]<=original[k],(s,k,float(own[k]),float(original[k]))
    return own,original,p,r

def chord(s,cost):
    z=[0]+[cost[k] for k in ('linear','quadratic','cubic')]
    w=[0]+[cost[k] for k in ('tail1','tail2')]
    weights=[F(a,coeff[s]['den']) for a in coeff[s]['counts']]
    assert len(weights)==64 and all(0<=v<=1 for v in weights)
    dt=J/len(weights)
    factor=exphi(c*dt)
    r=root(price(None))
    X=A=B=C=F()
    for y in weights:
        Y=rnd(X*factor+y*(factor-1)/c)
        assert Y>=X
        I=[dt*sum(X**j*Y**(k-j) for j in range(k+1))/(k+1) for k in range(7)]
        L=price(y)
        A+=dt*L
        B+=2*(r*sum(v*I[j] for j,v in enumerate(z))+root(L)*sum(v*I[j] for j,v in enumerate(w)))
        for d in (z,w):C+=sum(v*t*I[i+j] for i,v in enumerate(d) for j,t in enumerate(d))
        X=Y
    assert A<=rat(ctrl[s]['main']) and B<=rat(ctrl[s]['cross']) and C<=rat(ctrl[s]['terms_squared'])
    assert A+B+C<=rat(ctrl[s]['upper'])
    return dict(main=text(A),cross=text(B),squared=text(C),upper=text(A+B+C),last_g=text(X))

def trial(s,record,cost):
    start,end=F(record['start']),F(record['end'])
    power=record['power']
    speed=lambda x:start+(end-start)*x**power
    G=lambda x:J*exphi(c*J)*(start*x+(end-start)*x**(power+1)/(power+1))
    N=256
    A=B=C=F()
    r=root(price(None))
    lo=price(start)
    for i in range(1,N+1):
        x=F(i,N)
        hi=price(speed(x))
        L=max(lo,hi)
        g=G(x)
        v=sum(cost[k]*g**j for j,k in enumerate(('linear','quadratic','cubic'),1))
        w=cost['tail1']*g+cost['tail2']*g*g
        A+=L
        B+=2*(r*v+root(L)*w)
        C+=v*v+w*w
        lo=hi
    assert J*A/N<=rat(record['main']) and J*B/N<=rat(record['cross']) and J*C/N<=rat(record['error2'])
    assert J*(A+B+C)/N<=rat(record['upper'])
    return text(J*(A+B+C)/N)

def run(s):
    own,old,p,r=audit_coeff(s)
    return dict(visible=text(price(None)),linear_p=p,quadratic_p=r,
                rates={k:text(v) for k,v in own.items()},reported=ctrl[s]['upper'],
                trials=[trial(s,m,own) for m in fbase['trials'][s]],
                rounded_rates=chord(s,old),direct=chord(s,own))
if __name__=='__main__':print(json.dumps({s:run(s) for s in 'AB'},indent=2))
