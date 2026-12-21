"""Condition on the clean physical path, grouping by the exact sensor slots."""
from upper import *
from collections import defaultdict
s=list(map(F,['.000747662','.000438392','.000223659']))
assert all(0<F(a)<=b for a,b in zip(load('paired_caps/narrow')['noise_upper'],s,strict=True))
def words():
    labels=defaultdict(list)
    for r,i in product(range(4),legs):
        for sign in (1,-1):
            t=[r+int((j==i)==(sign==1))for j in legs]
            for m in range(1,8):
                noise=tuple((j,t[j])for j in legs if (m>>j)&1)
                clean=tuple((j,t[j])for j in legs if not((m>>j)&1))
                labels[noise].append((clean,W[i]*sign))
    return labels
def exposure(i,n):
    assert 0<=n<=2
    v=[((i,j),rho[i]**(n-j))for j in range(n+1)]
    if n:v.append(((i,-n),F(1)))
    return v
def item(items):
    start=min((t for H,_ in items for i,t in H),default=0)
    poly=Counter()
    for J,c in items:
        for terms in product(*(exposure(i,t-start)for i,t in J)):
            poly[tuple(x for x,v in terms)]+=c*prod(v for x,v in terms)
    assert len(items)<=24
    v=prices(h)[1]
    base=Counter();error=F()
    for L,x in poly.items():
        c=rnd(abs(x)+F('1e-14'))
        if all(j>=0 for i,j in L):
            alpha=tuple(int((p,0)in L)for p in legs)
            base[alpha]+=c*c*prod(v[i]for i,j in L if j)
        else:
            def m4(i,j):
                if j<0:return D4[i]*(1-exp(-j*h*q[i])[0])/q[i]
                if j>0:return root(2*v[i]**2,4)
                return fieldL[4][i]
            error+=c*prod(m4(i,j)for i,j in L)
    return rnd((root(supported(base))+error)**2)
def sensor():
    n=Counter();a=Counter()
    for S,items in words().items():
        n[len(S)]+=1
        a[len(S)]+=item(items)*prod(s[i]for i,t in S)/32
    return dict(counts=dict(n),parts={j:out(x)for j,x in a.items()},upper=out(sum(a.values())))
if __name__=='__main__':
    result=json.loads(json.dumps(sensor()))
    print(result)
    f=here/'sensor.json'
    if '--store'in sys.argv:
        with f.open('x')as t:json.dump(result,t,indent=1);t.write('\n')
    else:assert result==json.loads(f.read_bytes())
