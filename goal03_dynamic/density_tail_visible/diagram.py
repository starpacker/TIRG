"""Wick networks for exact sixth-moment transfer of the full comparison flow."""
from network import *
PREC=10**44
SCALE=3*PREC**2
n=len(S)
axes=np.array(S,dtype=np.int32)
alts=np.array([[ix[tuple(x*q[i]for x,i in zip(s,p))]for q in S]for s in product([-1,1],repeat=3)for p in permutations(range(3))],np.int32)
assert alts.shape==(48,n)
def toid(A):
    r=np.all(np.abs(A)<=3,axis=-1)
    ids=np.full((7,7,7),-1,np.int32)
    ids[tuple((axes+3).T)]=np.arange(n,dtype=np.int32)
    ans=np.full(r.shape,-1,dtype=np.int32)
    ans[r]=ids[tuple((A[r]+3).T)]
    return ans
def flat(Y):
    i=0
    for j in Y[:-1]:i=i*n+j
    return i
def orbits(d):
    b=np.arange(n**(d-1),dtype=np.int32)
    R=[b//n**k%n for k in range(d-2,-1,-1)]
    last=toid(-sum(axes[r]for r in R));ok=last>=0
    Y=np.array([x[ok]for x in R+[last]])
    del R,last,b
    m=flat(Y)
    for perm in alts:
        np.minimum(m,flat(perm[Y]),out=m)
    reps,rev,counts=np.unique(m,return_inverse=True,return_counts=True)
    table=np.full(n**(d-1),-1,np.int32)
    table[ok]=rev.ravel()
    Z=Y[:,m==flat(Y)]
    assert np.array_equal(flat(Z),reps)
    return Z,table,counts.astype(object)
REP={};ID={};COUNT={}
for d in [2,4]:REP[d],ID[d],COUNT[d]=orbits(d)
def index(A):
    m=ID[len(A)][flat(A)]
    assert np.all(m>=0)
    return m
def apply(A,idx):
    z=np.argsort(idx)
    return [A[j]for j in z]
@cache
def edges(n1,n2,r):
    d=n1+n2-2*r
    if not d:
        return REP[n1],n-1-REP[n1],None
    R=REP[d]
    if r==1:
        j=toid(-sum(axes[a]for a in R[:n1-r]))
        assert (j>=0).all()
        return np.vstack((R[:n1-r],j)),np.vstack((n-1-j,R[n1-r:])),None
    j=np.arange(n**(r-1),dtype=np.int32)
    vv=np.array([j//n**i%n for i in range(r-1)])
    p=sum(axes[a]for a in vv)
    z=np.zeros((len(R[0]),3),dtype=np.int32)-sum(axes[a]for a in R[:n1-r])
    tail=toid(z[:,None,:]-p[None,:,:])
    wh,cols=np.nonzero(tail>=0)
    offsets=np.r_[0,np.nonzero(wh[:-1]!=wh[1:])[0]+1]
    assert len(offsets)==len(R[0])
    J=np.vstack((vv[:,cols],tail[wh,cols]))
    return np.vstack((R[:n1-r,wh],J)),np.vstack((n-1-J,R[n1-r:,wh])),offsets
@cache
def raw(d,projection=None):
    def b(i,j):
        u=shift(i,j)
        if shell(u)>81 or (projection and shell(u)!=projection):return 0
        z=(shell(i)-shell(u))*q(i)+(shell(j)-shell(u))*q(j)
        t=(z/(50*(q(i)+q(j)+q(u))))**2/(q(i)*q(j))
        assert t<F(1,2)
        m=isqrt(int(PREC**2*t))
        return m if z>0 else -m
    if d==2:
        return np.array([12*sum(b(S[i],j)**2 for j in S)for i in REP[2][0]],dtype=object)
    v=np.array([[b(i,j)for j in S]for i in S],dtype=object)
    i,j,k,l=REP[4]
    return v[i,j]*v[k,l]+v[i,k]*v[j,l]+v[i,l]*v[k,j]
memo={}
def contract(G):
    val=1
    while True:
        C=choice(G)
        if not C:return val, G
        i,j=C
        (a,p,b,q,r),K=arrange(G[i],G[j])
        rest=[t for h,t in enumerate(G)if h not in(i,j)]
        z=(a,p if a[0]!='W' else (),b,q if b[0]!='W' else (),r)
        if z not in memo:
            left,right,off=edges(len(p),len(q),r)
            A=memo[a][index(apply(left,p))]
            B=memo[b][index(apply(right,q))]
            if not K:
                s=sum(A*B*COUNT[len(p)])
                assert isinstance(s,int)
                val*=s
            elif off is None:
                memo[z]=A*B
            else:
                for u in range(0,len(off),512):
                    l=off[u]
                    h=off[u+512] if u+512<len(off)else len(A)
                    if not u:Y=np.empty(len(off),dtype=object)
                    Y[u:u+512]=np.add.reduceat(A[l:h]*B[l:h],off[u:u+512]-l)
                memo[z]=Y
        if K:rest.append((z,K))
        G=rest
@cache
def rows(key,i,j):
    # Sum all orbit copies for the chosen two directed momenta.
    if key[0]=='W' and (i,j)!=(0,1):return rows(key,0,1)
    tab=np.zeros((n,n),dtype=object)
    V=memo[key]**2*COUNT[4]
    a,b=REP[4][i],REP[4][j]
    for g in alts:
        np.add.at(tab,(g[a],g[b]),V)
    assert all(x%48==0 for x in tab.flat)
    return tab//48
@cache
def split_mass(key,i,x,y,j,k,z,w):
    A=rows(key,i,x)
    B=rows(j,k,z)
    V=Counter()
    # a+ u is total on the selected faces. For 2 legs take complement among the three free labels.
    for l in range(n):
        left=[(tuple(a for a in S[r])if y==1 else minus(shift(S[l],S[r])),v)
              for r,v in enumerate(A[l])if v]
        right=[(tuple(a for a in S[r])if w==1 else shift(S[l],minus(S[r])),v)
               for r,v in enumerate(B[n-1-l])if v]
        for a,u in left:
            for b,t in right:
                p=shift(a,b)
                V[p]+=u*t
    return V
def groups(G,front,b):
    face=set(e for k in b for e in G[k][1])
    if len(front)==1:
        a,=front
        k,W=G[a]
        i,j=(t for t,e in enumerate(W)if e in face)
        D=rows(k,i,j)
        H=Counter()
        for s,t in product(range(n),repeat=2):
            if D[s,t]:H[shift(S[s],S[t])]+=D[s,t]
        return H
    a,b=front
    k,I=G[a];l,J=G[b]
    edge,=set(I)&set(J)
    def side(h,I):
        y=[t for t,e in enumerate(I)if e in face]
        assert len(y) in (1,2)
        x=y[0]if len(y)==1 else next(t for t,e in enumerate(I)if e not in face and e!=edge)
        i=I.index(edge)
        if h[0]=='W':i,x=0,1
        return h,i,x,len(y)
    return split_mass(*side(k,I),*side(l,J))
def remaining(G):
    # Exactly 3 merged groups. At most one internal contraction per group.
    assert len(G) in (5,6)
    for p in pair(tuple(range(4 if len(G)==5 else 6))):
        if not all(set(G[a][1])&set(G[b][1]) for a,b in p):continue
        if len(G)==5:p=p+((4,),)
        if len(G)==5:
            a,b,c=groups(G,p[0],p[2]),groups(G,p[1],p[2]),groups(G,p[2],p[0])
        else:
            a,b,c=[groups(G,p[i],p[(i+1)%3])for i in range(3)]
        assert all(d.get(minus(k))==v for d in [a,b,c] for k,v in d.items())
        return sum(isqrt(u*b[k]*c[k])+1 for k,u in a.items()if b[k]*c[k])
    raise ValueError('not pairable')
def result(projection=None):
    assert not memo
    for d in [2,4]:memo['W',d]=raw(d,projection)
    data={}
    for j in range(2,7):
        tot=err=count=nrest=0
        by=Counter()
        for deg,e,c in all_graph(j):
            v,G=contract(build(deg,e))
            count+=1
            if G:
                err+=c*abs(v)*remaining(G)
                nrest+=1
            else:
                tot+=c*v
                by[deg.count(4)]+=c*v
        a=F(tot,SCALE**j);b=F(err,SCALE**j)
        print(j,count,nrest,float(a),float(b),[float(F(by[i],SCALE**j)) for i in range(j+1)],flush=True)
        gap=F(1,10**27)
        data[str(j)]=dict(central=[text(a-b-gap,False),text(a+b+gap)],graphs=count,open=nrest,
                        exact=int(tot),error=int(err),denominator=SCALE**j)
    return data
if __name__=='__main__':
    data=result()
    f=here/'network.json'
    if '--write' in sys.argv:
        with f.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
    else:assert json.loads(f.read_bytes())==data
