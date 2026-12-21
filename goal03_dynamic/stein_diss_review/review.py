"""Independent audit of the zeroth column and selected dissipation certificates."""
from pathlib import Path
from math import factorial as fac,prod,isqrt,ceil
from fractions import Fraction as F
from collections import Counter
from functools import cache
import json,sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'stein_cv'))
from verify import S,o,K,neg,q,m,ell,C,R,d,base,e0,e1,pairs
sys.path.insert(0,str(root/'late_cv'))
from fallback import half_gamma
assert __debug__

def load(name):return json.loads((root/name).read_bytes())
def read(name):return load('stein_diss/'+name+'.json')
sign=load('stein/signed.json')['bounds']
op=load('stein_op/checked.json')['order']
err=load('stein/noise.json')['bounds']
single,joint,column,block,price=(read(x) for x in ('single','joint','column','block','price'))
idx={v:j-61 for j,v in enumerate(S)}
assert all(idx[neg(i)]==-idx[i] for i in S)
s=10**9
unit=10**32

def upper(x,p=2):
    x=F(x)
    assert x>=0 and p>=1
    a,b=x.numerator*unit**p,x.denominator
    z=0
    for k in range(((a//b).bit_length()+p-1)//p,-1,-1):
        t=z+(1<<k)
        if t**p*b<a:z=t
    return F(z+1 if a else 0,unit)


def rnd(x):
    return F(ceil(unit*x),unit)


def show(x):
    v=ceil(x*10**15)
    return str(v//10**15)+'.'+str(v%10**15).zfill(15)


def grid(x,var):
    n=isqrt((x*x*s*s/var)//1)
    assert n*n*var<=x*x*s*s<(n+1)**2*var
    return n if x>=0 else -n


def h(k,i,j):
    return ell(i)*C(o,i)*C(k,j) if i!=o else F()


def row(k):
    # Coefficient dictionary for a single complex output M_{k,0}.
    r=Counter()
    if k==o:r[()]=grid(-e1/m,F(1))
    l=(C(o,k)*(base(k)-d(o,k))+C(k,k)*(base(o)-d(k,neg(k))))/2
    r[(idx[k],)]=grid(l,q(k))
    for i,j in pairs[k]:
        w=(h(k,i,j)+h(k,j,i))/2
        if k==o:w+=ell(o)*R(o,i)
        r[tuple(sorted((idx[i],idx[j])))]+=grid(w,q(i)*q(j))
    return r


def accumulate(tot,r):
    # Explicit Wick pairing of a row with its conjugate. Cross-pairs only.
    for u,x in r.items():
        for v,y in r.items():
            z=x*y
            w=tuple(-i for i in v)
            tot[len(u)+len(v)][tuple(sorted(u+w))]+=z
            for i,a in enumerate(u):
                for j,b in enumerate(w):
                    if a+b==0:
                        remain=u[:i]+u[i+1:]+w[:j]+w[j+1:]
                        tot[len(remain)][tuple(sorted(remain))]+=z
            if len(u)==len(v)==2 and u==v:
                tot[0][()]+=z*(1+(u[0]==u[1]))


def grams():
    tot=[Counter() for _ in range(5)]
    def extract():
        return [sum(v*v*prod(fac(t) for t in Counter(w).values()) for w,v in group.items()) for group in tot]
    for k in S:
        if k!=o:accumulate(tot,row(k))
    off=extract()
    accumulate(tot,row(o))
    full=extract()
    g=read('gram')
    assert g['scale']==s and full==[d[0][0] for d in g['gram']]
    return off,full


def hermite_moments(c):
    # Convert He_0,...,He_4 to ordinary monomials before multiplying.
    c=[upper(F(x,fac(i)*s**4)) for i,x in enumerate(c)]
    b=[c[0]-c[2]+3*c[4],c[1]-3*c[3],c[2]-6*c[4],c[3],c[4]]
    p=[F(1)]
    for k in range(1,8):
        a=[F()]*(len(p)+4)
        for i,x in enumerate(p):
            for j,y in enumerate(b):a[i+j]+=x*y
        p=a
        yield upper(sum(v*prod(range(1,i,2)) for i,v in enumerate(p) if i%2==0),2*k)


def scalar():
    # Gaussian masses by the complementary error function instead of bin suprema.
    t=[half_gamma(F(i*i,20000))[1] for i in range(1001)]
    coeff=[(h(o,i,neg(i))+ell(o)*R(o,i))/q(i) for i in S]
    assert min(coeff)>0
    c=coeff[61]
    d0=-e1/m
    a=F('.08033148')
    a2=(C(o,o)*(base(o)-d(o,o)))**2/m
    assert a*a<=a2<(a+F(1,10**8))**2
    low=1+d0-sum(coeff)-a2/(4*c)
    assert low>F('.9')**2
    stats={p:F() for p in range(2,15,2)}
    for j in range(1000):
        prob=rnd((t[j][1]-t[j+1][0])/2)
        for sign0 in (1,-1):
            l,r=sorted((F(sign0*j,100),F(sign0*(j+1),100)))
            f=lambda x:1+d0+a*x+c*(x*x-1)
            q0=min(f(l),f(r),f(min(r,max(l,-a/(2*c)))))
            q1=max(f(l),f(r))
            u=max(upper(q1)-1,1-upper(q0)+1/F(unit))
            for p in stats:stats[p]+=rnd(prob*u**p)
    # Two-sided tail of |N(0,1)| at ten.
    g=t[-1][1]
    phi=F('.399')*half_gamma(F(50))[0][1]
    for p in stats:
        g=2*phi*10**(p-1)+(p-1)*g
        stats[p]=upper(stats[p]+g*(c+a/10+abs(d0-c)/100)**(p//2),p)
        assert stats[p]<=F(single[str(p)]['main'])
    # Cumulants of the remaining centered independent weighted chi-squares.
    cm=[F(1),F()]
    for j in range(2,15):
        cm.append(sum(2**(r-1)*sum(y**r for y in coeff[:61]+coeff[62:])*cm[j-r]*
                      fac(j-1)/fac(j-r) for r in range(2,j+1)))
    error={}
    for p in stats:
        error[p]=(upper(cm[p],p)+upper(prod(range(1,p,2)),p)/10**8)/F('1.8')
        assert error[p]<=F(single[str(p)]['diagonal_remainder'])
    return stats,error


def audit_column():
    off,full=grams()
    main,diag=scalar()
    rows={}
    for p,x,y in zip(range(2,15,2),hermite_moments(off),hermite_moments(full)):
        a=str(p)
        e=F(err[a]['error'])
        assert (y+e)/F('1.539')<=F(joint[a]['zero'])
        assert x+e<=F(single[a]['column_offdiag'])
        z=upper((main[p]+diag[p])**2+(x+e)**2/(F('.9')*F('1.439')**2))
        assert z<=F(single[a]['zero'])
        rows[p]=dict(main=show(main[p]),off_upper=show(x+e),zero_upper=show(z))
    return dict(off_gram=off,zero_gram=full,columns=rows)


@cache
def exact_joint():
    # joint.py uses the unrounded bounds internally, before its printed 16 digits.
    full=[g[0][0] for g in read('gram')['gram']]
    return {p:(v+F(err[str(p)]['error']))/F('1.539')
            for p,v in zip(range(2,15,2),hermite_moments(full))}


def matrix(p,t,source):
    k=str(p)
    y=F(sign[k]['HS'])
    b=F(sign[k]['op'])
    if source=='price':return (p-1)*F(err[k]['N'])**2
    if source=='signed':return y**2+(p-2)*b**2
    a=exact_joint()[p] if source=='joint' else F(single[k]['zero'])
    if source=='block':b=min(b,F(op[k]['op']))
    a=min(a,b)
    u=upper((1+9*t)**(2-p),p)
    assert 0<u<=1
    z=u*b**2+(1-u)*a**2
    if source=='block':
        # Cayley-Hamilton trace recurrence, using the square of each cross term.
        cross2=u*(F(single[k]['column_offdiag'])/F('1.439'))**2*(a+b)**2
        trace=a*a+u*b*b
        det=u*a*a*b*b-cross2
        P,Q=2,trace
        for _ in range(2,p//2+1):
            P,Q=Q,Q*trace-P*det
        z=min(z,upper(Q,p//2),b*b)
    return y*y+(p-2)*z


@cache
def gamma(p,H):
    v=F(81)/F('83.974')
    u=H*H/(2*v)
    # Direct binomial integration after translating the gamma integration domain.
    total=sum(u**i*fac(60+p-i)/(fac(i)*fac(60-i)) for i in range(61))
    # exp(u) >= [sum (u/8)^j / j!]^8
    poly=F(1)
    for i in range(150,0,-1):poly=1+poly*u/(8*i)
    return (v/H)**2*upper(total/poly**8,p//2)


def reprice(source,p,label,item):
    H,beta,eta,lam=map(F,[item[x] for x in ('H','beta','eta','lam')])
    t=F(item.get('t','0'))
    assert H>0 and 0<eta<1 and 0<beta<1 and t>=0
    tail=F('.1944')*gamma(p,H)/beta
    mat=matrix(p,t,source)
    if 'noise2' in item:
        assert tail<=F(item['tail2'])
        assert mat<=F(item['noise2']),(source,p,label,'noise')
    c=1-F('.03058')*H-F('.0486')/(1-beta)
    assert eta*t<=lam<=c+(1-eta)/81-(H/50)**2/(1-eta)
    r=F('.00141911')
    C=tail+mat
    ans=F(item['upper'])
    if label=='root':
        assert eta*ans**2>=C+r*ans
    else:
        eps=F(label)
        assert t*eps<1
        B=(eta-eps*lam)/(1-t*eps)
        L=(lam-t*eta)/(1-t*eps)
        assert B>0 and L>0
        x=((p-1)*r+upper(((p-1)*r)**2+4*p*(p-2)*C*B))/(2*p*B)
        assert ans*p*L>=x**(p-2)*(2*C+r*x),(source,p,label)


def run():
    assert abs(e0)<F('.00141911')
    # Independent check of the nonzero input convolution constant.
    def sumk(k):
        return sum(F(K(k),K(i)*K(j)*(1 if 0<K(tuple(a-b for a,b in zip(i,j)))<=81 else 2))
                   for i,j in pairs[k] if i!=o and j!=o)
    const=max(sumk(k) for k in S if k!=o)
    assert const<F('1.529')**2
    counts=Counter()
    for k,t in price.items():
        for name,rows in [('price',t),('signed',joint[k]['signed']),('joint',joint[k]['joint']),
                          ('column',column[k]),('block',block[k])]:
            for label,item in rows.items():
                reprice(name,int(k),label,item)
                counts[name]+=1
    assert set(counts.values())=={28}
    return dict(**audit_column(),rechecked=counts,convolution_squared=str(const))


if __name__=='__main__':print(json.dumps(run(),indent=1))
