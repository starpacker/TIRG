"""Half-derivative and full-OU dual coefficients. All certificate arithmetic is rational."""
from pathlib import Path
from fractions import Fraction as F
from math import isqrt,ceil
from collections import Counter
from itertools import product
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_compensate'))
import field
def read(x):return json.loads((here.parent/(x+'.json')).read_bytes())
def root(x):
    x=F(x);assert x>=0
    return F(isqrt(x*10**44//1)+1,10**22)
def up(x):return str(ceil(x*10**12)//10**12)+'.'+str(ceil(x*10**12)%10**12).zfill(12)
p=[x for x in product(range(-3,4),repeat=3)if sum(t*t for t in x)<=9]
k=[9*sum(t*t for t in x)for x in p]
q=[field.m+v for v in k]
n=len(p)
assert n==123 and k[61]==0
ix={t:i for i,t in enumerate(p)}
s=sum(1/t for t in q)
outputs=[ix[i]for i in [(1,0,0),(1,2,0),(-1,-1,0)]]
sig2=F(read('density_mark_center/mass_checked')['sigma2'])
E=F(read('density_small_k/checked')['0']['budget'])+144*sig2-F('2.88')
N=F(read('density_mark_center/camera_checked')['N_camera'])
b0=F('1.974')
a=6*b0
h=F('.015')
def penalty(x):
    y=field.shifted(field.mul(x,x),-a)
    return field.mul(y,y)
def form(offer):
    src=(here.parent/'density_compensate/field.py').read_text(encoding='utf8')
    line='return y,base,slope'
    assert src.count(line)==1
    src=src.replace(line,'return y,[u+2*price*v for u,v in zip(base,penalty(x))],slope')
    ns=dict(__file__=field.__file__,__name__='modified',penalty=penalty,price=h)
    exec(compile(src,'modified.py','exec'),ns)
    tab=ns['check'](offer)
    eta=F(offer['lam'])/2
    assert eta==F('.632310375')
    b=F(tab['I_upper'])*(1-eta)
    M=read('density_mark_center/mass')
    kk=F(M['k']);d=F(M['d'])
    assert kk==F('.357') and 144*kk-d==F(read('density_compensate/energy')['b'])
    assert kk*(1+F(M['alpha']))==1-eta
    cap=F(read('density_mark_center/mass_checked')['total'])/(4*kk)
    slack=144*kk-b
    assert slack>0
    U=(cap+d*d*F(M['sigma_g2'])/slack)/(36*h)
    return dict(form=tab,b=up(b),cap=up(cap),S_e2=up(U)),root(U)
def sub(i,j):return tuple(a-b for a,b in zip(i,j))
def shell(i):
    return [j for j in range(n)if k[j]==k[i]]
def gain(i):
    # The derivative along X(x) involves partial_b f_j at common momentum j-b.
    t=Counter()
    for j in shell(i):
        for b in range(n):
            t[sub(p[j],p[b])]+=1/q[b]**2
    return max(t.values())
def quad(i):
    # Active part of 2U_i-D_i. Ordered Y_a Y_b, no internal contraction.
    M=F();rho=F()
    for u in range(n):
        v=ix.get(sub(p[i],p[u]))
        if v is None:continue
        C=(q[u]*(q[u]-q[i])+q[v]*(q[v]-q[i]))/(50*(q[i]+q[u]+q[v]))
        D=F(k[u]+k[v]-k[i],100)
        z=(2*C-D)/(q[u]*q[v])
        rho=max(rho,abs(z))
        M+=z*z*q[v]
    return root((E)*M),4*root(E)*rho+root((1+sig2)*M)
def passive(i):
    return root(F(read('density_reverse_test/center')['squares'][str(k[i])]))
def full(i):
    # Consider the constant part of r separately in cubic normal ordering.
    R=Counter();T=Counter();U=Counter()
    for u in range(n):
        for v in range(n):
            w=ix.get(sub(sub(p[i],p[u]),p[v]))
            if w is None:continue
            z=1/(6*q[u]*q[v]*q[w])
            R['R']+=q[v]*q[w]*z*z
            R['V']+=q[u]*z*z
            R['G']+=q[u]*q[v]*q[w]*z*z
            T[u]+=z*z
            U[w]+=q[v]*z*z
    # The repeated-annihilation contraction uses max T. The mixed contraction
    # has the same norm cap by Cauchy on the two rows.
    r0=root(2*E*R['R'])+root(6*R['G'])
    r1=5*root(E*max(U.values()))
    r2=8*root(E*max(T.values()))+root(sig2*R['V'])
    d=abs(b0-F('.824')**2/2-s/2)
    r0+=d*(root((1+sig2)/q[i])+root(E/len(shell(i)))/q[i])
    r1+=d*root(sig2)/q[i]
    return r0,r1,r2
def all_rows(offer):
    tab,u=form(offer)
    rows={}
    for i in outputs:
        n0=len(shell(i))
        g=gain(i)
        b,c=quad(i)
        z=passive(i)
        A=z+u*(field.beta+root(s))/root(n0)+b
        B=2*u*root(g/F(n0))+c
        x,y,z0=full(i)
        # The passive quadratic is handled separately below.
        L=F('.412')
        group=[(v,ix.get(sub(p[i],p[v])))for v in range(n)]
        B2=[(L/(q[v]*q[w]),q[w])for v,w in group if w is not None]
        M=sum(z*z*t for z,t in B2)
        x+=root(E*M)+b
        y+=4*root(E)*max(z for z,t in B2)+root((1+sig2)*M)+c
        rows[str(k[i])]=dict(count=n0,xi=up(4*k[i]/q[i]**2),gain=up(g),P_g=up(z),quadratic=[up(b),up(c)],
                half=[up(A),up(B)],normal=[up(x),up(y),up(z0)])
    return dict(E=up(E),N_camera=up(N),**tab,rows=rows)
if __name__=='__main__':
    path=here/'offer.json'
    if '--fit'in sys.argv:
        sys.path.insert(0,str(here.parent/'density_reverse_mass'))
        from pilot import candidate
        v=candidate(lambda x:float(h)*(x*x-float(a))**2,lambda x:0,1.26462075,n=220,it=19)[0]
    else:v=json.loads(path.read_bytes())
    tab=all_rows(v)
    print(json.dumps({k:v for k,v in tab.items()if k!='form'},indent=1))
    if '--store'in sys.argv:
        for f,j in [(path,v),(here/'checked.json',tab)]:
            with f.open('x',encoding='ascii')as w:json.dump(j,w,indent=1);w.write('\n')
    else:assert json.loads(json.dumps(tab))==read('density_reverse_test/checked')
