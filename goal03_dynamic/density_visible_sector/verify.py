"""Audit mixed coefficients, positive-part integrals and the oriented triangle."""
from sector import *
from visible import Q
from itertools import combinations_with_replacement, permutations,product
from math import factorial as fac
from functools import cache
def force(k,i,j):
    w=lambda a,b:-F('.412')-F('.18')*sum(t*u for t,u in zip(a,b))
    m=(Q[k]*w(i,j)+Q[i]*w(neg(k),j)+Q[j]*w(neg(k),i))/(Q[i]+Q[j]+Q[k])
    return w(i,j)-m
def geometry_check(name,data):
    L,e,s,ho,oo=geometry(name)
    H=Counter();E=Counter();M=Counter();V=Counter()
    for i,j in combinations_with_replacement(K,2):
        k=tuple(x+y for x,y in zip(i,j))
        if k not in L:continue
        w=force(k,i,j)**2/(Q[i]*Q[j])
        if not w:continue
        if i not in L and j not in L:
            E[k]+=2*w if i==j else 4*w
            H[i]+=w
            if i!=j:H[j]+=w
        elif i in L and j in L:
            a,b,c=(L.index(z)%6 for z in (k,i,j))
            assert i!=j and a//3==b//3==c//3
            V[a,min(b,c),max(b,c)]+=4*w
        else:
            y,h=(i,j) if i in L else(j,i)
            M[h,k,L.index(y)%6]+=4*w
    assert E==e and max(H.values())==s and V==oo
    assert M=={(i,k,j):w for i,r in ho.items()for (k,j),w in r.items()}
    for k in L[:6]:
        table=data['rows'][str(k)]
        d=[F(t)for t in table['z']]
        # Recurrence of survival tails after adding one exponential.
        c={}
        for t in d:
            c={u:w*u/(u-t)for u,w in c.items()}
            c[t]=1-sum(c.values())
        assert c=={t:prod(t/(t-u)for u in d if u!=t)for t in d}
        assert all(sum(w*t**j for t,w in c.items())==
                   sum(prod(g)for g in combinations_with_replacement(d,j))for j in (1,2,3))
    print(name,'HH HO OO',len(E),len(M),len(V))
def raw(O):
    # Unordered quadratic terms in X, prior to any Wick ordering.
    P=Counter()
    U=defaultdict(list)
    for i,j in combinations_with_replacement(K,2):
        k=tuple(x+y for x,y in zip(i,j))
        if k in O:
            U[k].append((i,j,(1 if i==j else 2)*force(k,i,j)))
    for k in O:
        for i,j,w in U[k]:
            if i not in O or j not in O:continue
            for a,b,v in U[neg(k)]:
                P[tuple(sorted((i,j,a,b)))]+=w*v*(1 if a in O and b in O else 2)
    return {k:x for k,x in P.items()if x}
def normal_form(H):
    return tuple(sorted(Counter(H).items()))
def odd(H):
    f=Counter(H)
    return tuple(sorted((i,f[i]-f[neg(i)])for i in set(H)|set(map(neg,H)) if f[i]>f[neg(i)]))
@cache
def rawmoment(I):
    d=dict(I)
    if any(d[x]!=d.get(neg(x),0) for x in d):return F()
    zero=(0,0,0)
    r=d.get(zero,0)
    if r%2:return F()
    z=prod(range(1,r,2))/Q[zero]**(r//2)
    return z*prod(F(fac(v))/Q[k]**v for k,v in d.items()if k>neg(k))
def check_cross(data):
    O=geometry('B')[0][:3]
    P=raw(O+list(map(neg,O)))
    mean=sum(w*rawmoment(normal_form(H))for H,w in P.items())
    # Inner product of one raw quartic and the 48-element Reynolds average.
    pool=defaultdict(list)
    for H,w in P.items():pool[odd(H)].append((H,w))
    second=F()
    for perm in permutations(range(3)):
        for s in product([-1,1],repeat=3):
            for H,v in P.items():
                G=tuple(tuple(i[j]*t for j,t in zip(perm,s))for i in H)
                for J,w in pool[odd(tuple(map(neg,G)))]:
                    second+=v*w*rawmoment(normal_form(G+J))/48
    var=second-mean**2
    assert dec(mean)==data['mean']
    a=F(data['two'])+F(data['four'])
    assert 0<=a-var<2*F(1,10**21)
    print('B triangle mean and orbit variance',dec(mean),dec(var))
if __name__=='__main__':
    data=json.loads((here/'checked.json').read_bytes())
    for name in 'AB':geometry_check(name,data[name])
    check_cross(data['B']['cross'])
