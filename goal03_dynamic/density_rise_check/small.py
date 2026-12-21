"""Sparse Poisson correction for the high-Y subspace of the combined ninth rank."""
from reverse import *
from independent import lin,bias
from math import ceil
den=10**18
q=tuple(int(500*Q[k]) for k in modes)
def take_trial(work):
    A=[h for h in pick(work)if len(h)==9]
    images.cache_clear()
    base=data(work,A)
    rows=[]
    for H in A:
        low=high=F(0)
        for k,w in inward(H,False).items():
            a,b=base.get(k,(0,0))
            low+=w*(a if w>=0 else b)
            high+=w*(b if w>=0 else a)
        z=F(9,20)*(low+high)//1
        rows.append([H.hex(),low//1,ceil(high),z])
    return rows
def dot(i,j):return sum(a*b for a,b in zip(modes[i],modes[j]))
@cache
def pairs(a,b):
    k=plus(modes[a],modes[b])
    return [(bytes((t,u)),1+(t!=u)) for t,x in enumerate(modes)
            if (u:=num.get(plus(k,opp(x)),-1))>=t]
def emit(A):
    W=defaultdict(lambda:[0,0])
    def charge(H,a,b):
        assert b>0
        y=W[collapse(H)]
        y[0]+=a//b;y[1]-=(-a)//b
    for H,z in A.items():
        assert len(H)==9 and H.count(Z)==3
        v=500*z;d=sum(q[i]for i in H)
        charge(H,v*9*lin.numerator,d*lin.denominator)
        charge(H.replace(bytes((Z,)),b'',1),v*3*bias.numerator,d*bias.denominator)
        for n in [2,3,4]:
            for U,t in Counter(combinations(H,n)).items():
                i=num.get(plus(*(modes[x]for x in U)))
                if n==4 and i!=Z:continue
                if n==3 and i is None:continue
                r=list(H)
                for x in U:r.remove(x)
                R=bytes(r)
                a,b=U[:2]
                p=prod(q[x]for x in U)*d
                s=sum(q[x]for x in U)
                w=v*t
                if n==2:
                    if i==Z:charge(R,w*1000*lin.numerator,d*q[a]*lin.denominator)
                    if i is not None:
                        k=(90*dot(a,i)-206)*q[b]+(90*dot(b,i)-206)*q[a]
                        charge(R+bytes((i,)),2*w*k,p)
                    for J,g in pairs(a,b):charge(R+J,-w*250*s*g,p)
                elif n==3:
                    charge(R+bytes((i,)),-250000*w*s,p)
                    if i==Z:
                        c=U[2]
                        u=sum(q[j]*(-206-90*dot(l,m))for j,l,m in ((a,b,c),(b,c,a),(c,a,b)))
                        charge(R,1000*w*u,p)
                else:charge(R,-500**3*w*s,p)
    return W
def weight(H):
    return F(500**(len(H)+1)*prod(factorial(z)for z in Counter(H).values()),
          den**2*orbit(H)*prod(q[i]for i in H)*sum(q[i]for i in H))
@cache
def slot(x,r):
    T=defaultdict(F)
    for U in product(modes,repeat=r-1):
        a=plus(modes[x],*(opp(y)for y in U))
        if a not in num:continue
        V=tuple(num[y]for y in U)+(num[a],)
        v=F(-1,6)if r==3 else F(-206-90*dot(*V),500)
        T[sum(q[y]for y in V)]+=v*v*500**r/prod(q[y]for y in V)
    return T
@cache
def cost(x,r,t):
    x=num[shell(modes[x])]
    y=sum(v*500/(t-q[x]+s) for s,v in slot(x,r).items())
    return F(q[x],t)*y
def upcost(A,r):
    scale=10**55
    total=0
    for H,z in A.items():
        t=sum(q[x]for x in H)
        val=weight(H)*z*z*factorial(r)*comb(8+r,r)*sum(cost(x,r,t)for x in H)
        total+=ceil(val*scale)
    return F(total,scale)
def solve(trial):
    rows={bytes.fromhex(h):(a,b,z)for h,a,b,z in trial}
    A={h:z for h,(_,_,z)in rows.items()}
    assert len(A)==640
    W=emit(A)
    values=Counter()
    active=0;grid=10**50
    for H,(a,b,z)in rows.items():
        active+=max(0,a,-b)**2*weight(H)*grid//1
        W[H][0]+=a-z;W[H][1]+=b-z
    for H,(l,u)in W.items():
        if len(H)<9:k=str(len(H))
        elif H.count(Z)<3:k='9low'
        elif H in A:k='9trial'
        else:k='9outside'
        values[k]+=ceil(max(abs(l),abs(u))**2*grid*weight(H))
    sq={k:F(y,grid)for k,y in values.items()}
    sq['10']=upcost(A,2);sq['11']=upcost(A,3)
    full=F(json.loads((here/'nine.json').read_bytes())['combined']['all'][1])
    outside=root(full**2-F(active,grid))
    residual=(outside+root(sq['9outside']))**2+sq['9trial']
    total=residual+sum(v for k,v in sq.items()if k not in ('9outside','9trial'))
    return dict(unit='1e-6',terms=len(W),selected=len(A),original=str(full),
        lower_selected=fmt(isqrt(active//100)),other=up(outside),
        costs={k:up(root(v))for k,v in sq.items()},residual=up(root(residual)),joint=up(root(total)))
if __name__=='__main__':
    if len(sys.argv)>1:
        trial=take_trial(Path(sys.argv[1]));dump(trial,'trial.json')
    else:trial=json.loads((here/'trial.json').read_bytes())
    t=solve(trial);print(json.dumps(t,indent=1));dump(t,'small.json')
