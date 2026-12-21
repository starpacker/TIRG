"""Higher even contractions and deterministic terms for the same coupling."""
from check import *
from functools import cache
def sqrt_n(x,n):
    assert n>0 and x>=0
    a=ceil(x*base**n)
    l,r=0,1<<((a.bit_length()+n-1)//n)
    while l+1<r:
        m=(l+r)//2
        if m**n<a:l=m
        else:r=m
    return F(r,base)
def power(x,a):return sqrt_n(x**a.numerator,a.denominator)
mom['2']=read('burn_stein/transfer')['2']
supports=read('free_mean/checked')
supports['2']={'rows':read('strong_angular/supports')['2']}
@cache
def limit(p,t):
    a=S(p,0)
    d=T(p,0)
    v=a+t*d
    for _,_,_,x,y in supports.get(str(p),{'rows':[]})['rows']:
        x,y=F(x),F(y)
        # E s^p / x + E s^(p-2) T / y <= 1.
        u=min(a,x); l=max(F(0),x*(1-d/y))
        if u<l:l=u
        v=min(v,max(l+t*min(d,y*(1-l/x)),u+t*min(d,y*(1-u/x))))
    return v
def charge_p(p,t):
    low=2*(p//2)
    h=(p-low)/2
    if not h:return limit(low,t)
    return power(limit(low,t),1-h)*power(limit(low+2,t),h)
def hermite(j,tab,arm,r,random_only):
    a=[F()]*(2*(3-j)+1)
    for m,n in product(range(int(random_only),4-j),repeat=2):
        for h in range(min(m,n)+1):
            x=tab[m,m-h if arm=='input' else h]
            y=tab[n,n-h if arm=='input' else h]
            d=sum(q*y[k] for k,q in x.items() if k in y)
            a[m+n-2*h]+=comb(m,h)*comb(n,h)*fac(h)*root(d)
    q=[F(1)]
    for _ in range(r//2):
        t=[F()]*(len(q)+len(a)-1)
        for i,u in enumerate(q):
            for l,v in enumerate(a):
                for h in range(min(i,l)+1):
                    t[i+l-2*h]+=u*v*comb(i,h)*comb(l,h)*fac(h)
        q=[F(ceil(x*base),base) for x in t]
    return sum(fac(i)*x*x for i,x in enumerate(q))
def prices(j,r,t):
    alpha=F(r-1,r)
    p=2*j/alpha
    tab=bins(j,F(1),t,lambda x:power(x,alpha))
    P=charge_p(p,t)
    out=[]
    for ran in ([False,True] if j==2 else [False]):
        m={arm:hermite(j,tab,arm,r,ran) for arm in ('input','output')}
        out.append(dict(j=j,r=r,p=str(p),t=str(t),random_only=ran,
              upper_p=text(P),moments={k:text(a) for k,a in m.items()},
              cost=text(sqrt_n(min(m.values())*P**(r-1),2*r))))
    return out
@cache
def bins_det(j):
    data={i:Counter() for i in index}
    if j==2:
        for a,b in product(index,repeat=2):
            if a+b in index:
                k=index[a]+index[b]
                data[a+b][k]+=(5*(k-index[a+b])-206)**2
    if j==3:
        for a,b in product(index,repeat=2):
            k=index[a]+index[b]
            for c in index:
                if a+b+c in index:data[a+b+c][k+index[c]]+=1
    return data
def det(j,t):
    d=max(sum(F(x)/(1+t*F(k,j)) for k,x in row.items()) for row in bins_det(j).values())
    q=limit(2*j,t)
    return dict(j=j,t=str(t),deterministic_L2=text(d),upper_p=text(q),cost=text(root(d*q)/(500 if j==2 else 6)))
def run():
    trial=[]
    for j in [1,2]:
        for r in [2,4,6]:
            for t in map(F, [1,2,4,8,16] if j==1 else [2,5,10,20,40]):
                trial.extend(prices(j,r,t))
    de={j:min((det(j,F(t)) for t in [1,2,4,8,16,32]),key=lambda q:F(q['cost'])) for j in [2,3]}
    best={k:min((row for row in trial if (row['j'],row['random_only'])==z),key=lambda q:F(q['cost']))
           for k,z in zip(['one','two','two_random'],[(1,False),(2,False),(2,True)])}
    E=comparison()
    second=min(F(best['two']['cost']),F(best['two_random']['cost'])+F(de[2]['cost']))
    total=root(sum(E))+F(best['one']['cost'])+second+min(F(de[3]['cost']),cubic())
    return dict(gamma_rank2=list(map(text,E)),gamma_norm=text(root(sum(E))),trial=best,det=de,
        norm=text(total),D2=text(total**2))
if __name__=='__main__':print(json.dumps(run(),indent=1))
