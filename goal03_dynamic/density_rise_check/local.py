"""Pilot response to a projection of the ninth-rank source on its large three-Y rows."""
from reverse import *
from pilot import matching
from independent import lin,bias
def gram(H):
    return prod(factorial(t)for t in Counter(H).values())/(orbit(H)*prod(float(Q[modes[i]])for i in H)*sum(float(Q[modes[i]])for i in H))
@cache
def rate(U):return sum(float(Q[modes[i]])for i in U)
def v(H):
    return float(Q[modes[H]])
def dot(a,b):
    return sum(x*y for x,y in zip(modes[a],modes[b]))
@cache
def two(i,j):
    p=plus(modes[i],modes[j])
    out=[]
    for k,u in enumerate(modes):
        t=num.get(plus(p,opp(u)),-1)
        if t>=k:out.append((bytes([k,t]),-.5*(1+(k!=t))*(1/v(i)+1/v(j))))
    return out
def push(A):
    W=Counter()
    for H,alpha in A.items():
        x=alpha/rate(H)
        W[H]+=len(H)*float(lin)*x
        if H.count(Z):W[collapse(H.replace(bytes([Z]),b'',1))]+=x*float(bias)*H.count(Z)
        for n in [2,3,4]:
            for K,m in Counter(combinations(H,n)).items():
                y=x*m
                p=plus(*(modes[k]for k in K))
                u=num.get(p)
                if n>2 and u is None:continue
                if n==4 and u!=Z:continue
                R=list(H)
                for j in K:R.remove(j)
                R=bytes(R)
                if n==2:
                    a,b=K
                    if u==Z:W[collapse(R)]+=y*2*float(lin)/v(a)
                    if u is not None:
                        b2=2*((.18*dot(a,u)-.412)/v(a)+(.18*dot(b,u)-.412)/v(b))
                        W[collapse(R+bytes([u]))]+=y*b2
                    for P,t in two(a,b):W[collapse(R+P)]+=t*y
                else:
                    inv=y/prod(v(k)for k in K)
                    if n==3:
                        a,b,c=K
                        if u==Z:
                            b3=sum(v(i)*(-.412-.18*dot(j,k))for i,j,k in [(a,b,c),(b,c,a),(c,a,b)])
                            W[collapse(R)]+=2*b3*inv
                        W[collapse(R+bytes([u]))]-=inv*rate(K)
                    else:W[collapse(R)]-=inv*rate(K)
    return W
@cache
def raw_pairs(i):
    return [(j,k,(.412+.18*dot(j,k))**2*(1+int(j!=k))/(v(j)*v(k)))
          for j in range(123) if (k:=num.get(plus(modes[i],opp(modes[j])),-1))>=j]
@cache
def upper(r,j,d):
    k=tuple(sorted(map(abs,modes[j])))
    f=classes.index(k)
    x=d-v(j)
    if r==2:
        return sum(y/(x+v(a)+v(b))for a,b,y in raw_pairs(j))
    return sum(cnt*500**3/prod0/(x+y/500)for U,cnt,prod0,y in matching(f))/36.
def raise_bound(A,r):
    val=0.
    for H,x in A.items():
        n=len(H);m=n+r-1;d=rate(H)
        t=factorial(r)*comb(m,r)*sum(v(i)*upper(r,i,d)for i in H)/d
        val+=x*x*gram(H)*t
    return val**.5
def try_rows(space):
    A=[H for H in pick(space)if len(H)==9]
    images.cache_clear()
    source=data(space,A)
    trial={}
    for H in A:
        x=sum(v*sum(source.get(t,(0,0)))for t,v in inward(H,False).items())
        trial[H]=float(x)/2e18
    assert len(trial)==640
    return trial
def solve(A):
    W=push(A)
    charge=Counter()
    trial=sum(g*g*gram(H)for H,g in A.items())**.5
    assert .50564<trial<.50565
    all0=float(json.loads((here/'nine.json').read_bytes())['combined']['all'][1])
    for t,x in W.items():
        if t in A:continue
        if len(t)<9:k=str(len(t))
        elif t.count(Z)<3:k='9low'
        else:k='9outside'
        charge[k]+=x*x*gram(t)
    y={k:t**.5 for k,t in charge.items()}
    for r in [2,3]:y[str(8+r)]=raise_bound(A,r)
    y0=(all0**2-trial**2)**.5
    def price(alpha):
        new=sum(((1-alpha)*g+alpha*W[H])**2*gram(H)for H,g in A.items())
        side=y0+alpha*y['9outside']
        full=(new+side**2+alpha**2*sum(x*x for k,x in y.items()if k!='9outside'))**.5
        return dict(selected=new**.5,upper_high=(new+side**2)**.5,combined_in_isolation=full)
    return dict(terms=len(W),source=all0,selected=trial,unselected=y0,
        emit_unit=y,proposals={str(t):price(t)for t in [.5,.75,.8,.9,1.]})
if __name__=='__main__':
    A=try_rows(Path(sys.argv[1]))
    d=solve(A);print(json.dumps(d,indent=1))
    if '--store'in sys.argv:dump(d,'local.json')
