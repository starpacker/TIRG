"""Keep the norm square centered at P-a along an auxiliary finite basis."""
from combine import *
from functools import cache
@cache
def linear(j):
    k=F(j,100)
    r=p.r
    trial=list(map(F,read('density_small_k/tests')[str(j)]))
    b=F(h['b']);eta=F(h['eta'])
    orig=r.b,r.eta
    try:
        r.b=b;r.eta=eta;r.data.cache_clear()
        a,d,f=r.data('free')
    finally:
        r.b,r.eta=orig
        r.data.cache_clear()
    vv=lambda x,y:sum(i*v for i,v in zip(x,y))
    a0=vv(a,trial)
    d0=vv(trial,[vv(row,trial) for row in d])
    p2=vv(trial,[vv(row,trial)for row in f])
    t=(1+k)/(1-eta)
    u=R-t*b
    z=a0/(d0+t*p2/u)
    Y=t*(b-a0*z)+R*(C-1)
    tab=read('density_small_k/checked')[str(j)]
    assert F(tab['t'])==t and F(tab['u'])==u and up(Y)==tab['budget']
    # Q(g,f_i)+<L psi,f_i> = <P, f_i>.
    L=[]
    for l,(i,n)in enumerate(r.basis):
        g=vv(d[l+1],trial)
        for (a1,b1),v in zip(r.basis,trial[11:]):
            g+=v*(r.pair((1,i,n),(3,a1,b1))-r.pair((1,i,n),(1,a1+1,b1)))
        L.append(g*t*z/u)
    return Y,u,L
def lowrows():
    inv={x:i for i,x in enumerate(points)}
    g=[bytes.maketrans(bytes(range(123)),bytes(inv[tuple(x[i]*s[i]for i in pmt)]for x in points))for s in product((-1,1),repeat=3)for pmt in permutations(range(3))]
    H={bytes([61])}
    for i in range(123):
        H.add(bytes(sorted((i,122-i))))
        for j in range(i,123):
            p1=tuple(-a-b for a,b in zip(points[i],points[j]))
            if p1 in inv and j<=inv[p1]:H.add(bytes([i,j,inv[p1]]))
    H.update(bytes(inv[tuple(k)]for k in coords)for _,coords,_,_ in read('density_four/four')['rows'])
    data={};rem={}
    m=F('2.974');beta=F('.824')
    s=sum(F(500,x)for x in q)
    bias=-beta-beta**3/6-beta*s/2+F('.02')*(123-m*s)
    lin=m-1-beta**2/2-s/2
    S=Counter()
    for w in sorted(H):
        A={bytes(sorted(w.translate(g0)))for g0 in g}
        if w!=min(A):continue
        n=len(w)
        z=w.count(61)
        v=w.replace(bytes([61]),b'')
        key=(bytes([z])+bytes(i+1 for i in v)).ljust(16,b'\0')
        assert key not in data
        lam=rate(w)
        if n==1:c=bias
        if n==2:c=lin/2
        if n==3:c=sum(F(q[j],500)*(F(sum(K[i]for i in w)-2*K[j],100)-beta/2)for j in w)/(3*lam)
        if n==4:c=-F(1,24)
        wt=F(len(A)*500**n*factorial(n)**2,prod(q[i]for i in w)*prod(factorial(x)for x in Counter(w).values()))*c*c
        for a in range(6):S[n,a]+=wt*lam**a
        data[key]=(w,n,crc32(v)%128,lam,wt,1 if c>0 else -1)
    assert all(p.r.S2[t]==v for t,v in S.items())
    assert len(data)==847
    return data
def diag(v,k):
    return v-R+(k*v if v>R else 0)
def metric2(k,ell,H,zs,cols):
    m=len(p.r.basis)
    A=np.zeros((m,m),dtype=object);T=np.zeros_like(A);cost=[F()for _ in range(m)]
    F0=np.zeros(m,dtype=object)
    U=np.zeros(m,dtype=object)
    L1=np.zeros(m,dtype=object)
    rhs=[[0]*ncol for _ in range(m)]
    for key,(word,n,_,v,wt,sign) in H.items():
        d=diag(v,k)
        q0=wt*abs(v-R)/d**2
        hit=[(i,scale(i)*v**a)for i,(a,b)in enumerate(p.r.basis) if b==n]
        assert key in zs
        for i,coef in hit:
            y=sign*F(zs[key],amp)*coef/d
            gx=F(rt(wt),P)
            F0[i]+=y*gx
            U[i]+=abs(y)/P
            for j,r in hit:
                A[i,j]+=wt*coef*r/d
                T[i,j]+=wt*coef*r
            cost[i]+=wt*coef**2/abs(d)
            b1=sign*(1 if d>0 else -1)*rt(q0*coef**2)
            for l,w in cols.get(key,[]):rhs[i][l]+=b1*w
    for i in range(m):L1[i]=scale(i)*ell[i]
    return A,T,F0,U,L1,rhs,[ebound(z,len(H))for z in cost]
def scale(i):
    a,n=p.r.basis[i]
    return F({1:100,2:5000,3:5,4:5}[n],100**a)
if __name__=='__main__':
    print(len(lowrows()))
    for j in (0,6,10):
        Y,u,L=linear(j)
        print(j,up(Y),up(u),[float(scale(i)*x)for i,x in enumerate(L)])
