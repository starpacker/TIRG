"""Uniform interval bounds on the 65 additive weakdual trial polynomials."""
from far import *
def coefficients():
    orb=lambda p:tuple(sorted(abs(i) for i in p))
    waves={p:orb(p) for p in cartesian(range(-3,4),repeat=3) if sum(i*i for i in p)<=9}
    count=Counter(waves.values())
    K={j:9*sum(v*v for v in j) for j in count}
    q={j:v+R('2.67010586735269') for j,v in K.items()}
    a={j:iv.sqrt(1-R('.002')*v) for j,v in q.items()}
    zero=(0,0,0)
    link=Counter()
    for x,i in waves.items():
        for y,j in waves.items():
            z=tuple(-u-v for u,v in zip(x,y))
            if z in waves:link[i,j,waves[z]]+=1
    key=lambda i,j,k:tuple(sorted((i,j,k)))
    edges={key(*t) for t in link}
    assert len(edges)==53
    h=R('.001');p=R('.94');eta=R('.83');xi=R('.9')
    C=sum(n*R('.02')*K[j]/q[j] for j,n in count.items())
    f={(i,j,k):R('.01')*(K[i]+K[j]-K[k]) for i,j,k in link}
    launch={}
    shift={}
    for i,j,k in edges:
        launch[i,j,k]=sum(f[x,y,z]*q[z]*a[x]*a[y] for x,y,z in ((i,j,k),(j,k,i),(k,i,j)))/3
        shift[i,j,k]=1-p*(1-a[i]*a[j]*a[k])
    A=R(0)
    W={e:R(0) for e in edges}
    D={j:R(0) for j in count}
    rows=[]
    for t in range(65):
        rows.append((A,W,D))
        if t==64:break
        m={j:R(0) for j in count}
        M={j:R(0) for j in count}
        for (i,j,k),n in link.items():
            U=3*W[key(i,j,k)]
            V=f[i,j,k]-U
            assert n%count[j]==0
            m[j]+=n//count[j]*V/q[i]
            M[j]+=4*(n//count[j])*V*U/q[i]
            if k==zero:
                assert n==count[j]
                M[j]+=(C-A)*U+A*V
        D={j:(1-2*h*p*q[j])*D[j]-h*p*xi*M[j] for j in count}
        W={(i,j,k):shift[i,j,k]*w+h*p*(launch[i,j,k]+eta*((C-A)/6+(m[i]+m[j]+m[k])/3)) for (i,j,k),w in W.items()}
        A=(1-p*(1-a[zero]))*A+p*h*(q[zero]*C+eta*sum(n*m[j]/q[j] for j,n in count.items()))
    return count,K,q,link,key,rows
def verify():
    count,K,q,link,key,rows=coefficients()
    s=(0,0,0)
    record={}
    def check(name,x,v):
        x=abs(x)
        assert x<R(v),(name,x,v)
        record[name]=max(record.get(name,0),float(x.b))
    for t,(A,W,D) in enumerate(rows):
        assert min(w.a for w in W.values())>=0
        oldA,oldW,oldD=rows[max(0,t-1)]
        check('A',A,'.348')
        check('l',A/iv.sqrt(q[s]),'.213')
        check('dl',(A-oldA)/iv.sqrt(q[s]),'.0041')
        check('radial sum',sum(n*abs(D[j]) for j,n in count.items()),'.416')
        check('radial max',max(abs(r).b for r in D.values()),'.00504')
        check('radial sigma',sum(2*n*(D[j]/q[j])**2 for j,n in count.items()),'.0000013225')  # squared
        check('radial bare',sum(2*n*(D[j]/(K[j]+1))**2 for j,n in count.items()),'.000004')
        check('radial shift',sum(n*D[j]*(1/R(1+K[j])-1/q[j]) for j,n in count.items()),'.0011')
        bins=[Counter() for i in range(6)]
        bare=R(0);lap=R(0);b=R(0);bareL=A
        for (i,j,k),n in link.items():
            v=W[key(i,j,k)];d=v-oldW[key(i,j,k)]
            r=n*36*v*v/(q[i]*q[j])
            bins[0][k]+=r/q[k]
            bins[1][k]+=r
            bins[2][i]+=r
            bins[3][k]+=n*9*v*v
            bins[4][k]+=n*36*d*d/(q[i]*q[j]*q[k])
            bare+=6*n*v*v/R((K[i]+1)*(K[j]+1)*(K[k]+1))
            if k==s:
                u=3*v/q[i]/iv.sqrt(q[s])
                check('bmax',u,'.0072');b+=n*u
                lap+=6*n*v
                bareL+=3*n*v*(1/R(K[i]+1)-1/q[i])
        for label,M,c in zip(['r','rgrad1','rgrad2','bilin2','dr'],bins,['.000368','.0151','.0151','9.31','.0000054']):
            check(label,max((M[i]/count[i]).b for i in count),c)
        check('v',sum(bins[0].values()),'.0273')
        check('var',sum(bins[0].values())/6+A*A/q[s],'.05')
        check('grad',sum(bins[1].values()),'1.224')
        check('dv',sum(bins[4].values()),'.0005')
        check('bare sigma',iv.sqrt(bare),'.079')
        check('bare L',bareL,'.374')
        check('lap',lap,'7.5')
        check('b',b,'.0632')
    print(record,flush=True)
@lru_cache(None)
def g0(p):
    if p==0:return R(1)
    return sum(comb(p-1,k-1)*g0(p-k)*factorial(k-1)*R('.0632')*R('.0144')**(k-1) for k in range(2,p+1))
@lru_cache(None)
def ug(p):
    if p==0:return R(1)
    if p==2:return iv.sqrt(R('.05'))
    l,v,r=R('.213'),R('.0273'),R('.000368')
    g=(v+(p-2)*r+(p-2)*mgf(p,v,r))/2
    k=2*((p+3)//4)
    z=(4*l*g0(k)**(R(1)/k)+g)/3
    w=iv.sqrt((p-1)*(l*l+z))
    c=l*l*ug(p-2)**(p-2)
    for _ in range(20):w=((p-1)*(c+z*w**(p-2)))**(R(1)/p)
    return w
@lru_cache(None)
def wpi(p):
    # z<=.05, even polynomial is positive and coefficientwise dominated.
    co=[R(1)]
    for _ in range(p):
        out=[R(0)]*(len(co)+4)
        for i,c in enumerate(co):
            for j in range(5):out[i+j]+=c/factorial(j)
        co=out
    return (28*sum(co[i]*ug(i)**i for i in range(0,len(co),2)))**(R(1)/p)+R(28)**(R(1)/p)*(p-1)*R('.00115')
def bareu(p):
    return (R('.374')*normdist(p)+R('.079')*(p-1)**R('1.5'))
def t4():
    P={p:wpi(p)**2 for p in range(4,26,2)}
    # The gamma factor 28 is loose in L2. Use the Gibbs L4 or L6 bound.
    P[2]=min(P[4].b,P[6].b)
    def delta(t):
        x=rr(t)/32
        return iv.exp(x)-sum(x**i/factorial(i) for i in range(5))
    total=R(0);t=F(0)
    for stop,step in [(F('.27'),F('.27')),(F('1.2'),F('.005')),(F('3'),F('.02')),(F('6'),F('.1')),(F(14),F('.5'))]:
        while t<stop:
            y=min(stop,t+step)
            pr=prob(t)
            z=min((val*pr**(1-R(2)/p)).b for p,val in P.items())
            total+=z*(delta(y)-delta(t))
            t=y
    b=sum(bareu(10*i)**i/factorial(i) for i in range(1,5))+1+R('.0011')+9*R('.002')
    tail=prob(t)**R('.8')*iv.exp(R('2.172')/5)*b*b
    print('w upper',[(p,float(iv.sqrt(x).b)) for p,x in P.items()])
    print('T4 square, extreme, RMS price',float(total.b),float(tail.b),float(iv.sqrt(total+tail).b))
    return iv.sqrt(total+tail)
if __name__=='__main__':verify();t4()
