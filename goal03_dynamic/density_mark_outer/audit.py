"""Small exact convolution oracle and independent differential identity, no sample path."""
from table import *
from fractions import Fraction as F
from itertools import product
def witness(cut,k):
    K=[v for v in product(range(-3,4),repeat=3)if sum(x*x for x in v)<=cut]
    a=K.index(k)
    zero=K.index((0,0,0))
    q=[F(2974,1000)+9*sum(u*u for u in v)for v in K]
    def neg(j):return len(K)-1-j
    def vdot(j,l):return sum(u*v for u,v in zip(K[j],K[l]))
    def diff(j,l):return tuple(u-v for u,v in zip(K[j],K[l]))
    def trim(p):
        z=p.copy()
        z[zero]-=F(103,125)
        return z
    def add(Z,w):
        for k,v in w.items():Z[k]+=v
    # Normal real-space field and generator with Delta=d_0^2+sum_{j!=0}d_j d_-j.
    def derivative(A,j):
        out=Counter()
        for w,c in A.items():
            if j in w:
                p=list(w);p.remove(j)
                out[tuple(p)]+=c*w.count(j)
        return out
    def linear(A,c):return Counter({w:c*v for w,v in A.items()})
    def multiply(A,B):
        V=Counter()
        for w,t in A.items():
            for z,v in B.items():V[tuple(sorted(z+w))]+=v*t
        return V
    Y=[Counter({(i,):F(1)})for i in range(len(K))]
    X=[t.copy()for t in Y]
    X[zero][()]+=F(103,125)
    B=[]
    for i in range(len(K)):
        z=linear(X[i],F(1974,1000)-q[i])
        for j in range(len(K)):
            v=diff(i,j)
            if v in K:
                l=K.index(v)
                add(z,linear(multiply(X[j],X[l]),-F(18,100)*vdot(j,l)))
            for l in range(len(K)):
                r=tuple(x-y for x,y in zip(v,K[l]))
                if r in K:add(z,linear(multiply(X[j],multiply(X[l],X[K.index(r)])),-F(1,6)))
        B.append(z)
    D=B[a].copy();add(D,linear(Y[a],q[a]))
    L=linear(D,-q[a])
    for j in range(len(K)):
        add(L,multiply(B[j],derivative(D,j)))
        add(L,derivative(derivative(D,j),neg(j)))
    def wick(A):
        c=Counter()
        def place(w,n,x):
            if not w:c[n]+=x;return
            j=w[0];place(w[1:],tuple(sorted(n+(j,))),x)
            for h,l in enumerate(n):
                if l==neg(j):place(w[1:],n[:h]+n[h+1:],x/q[j])
        for w,x in A.items():place(w,(),x)
        return c
    Q=L.copy()
    O=[]
    for j in range(len(K)):
        spin=derivative(B[a],j)
        add(spin,linear(derivative(B[neg(j)],neg(a)),-1))
        v=diff(a,j)
        ref=Counter()
        if v in K:
            ref=linear(Y[K.index(v)],F(4,100)*(q[j]-q[a]))
        assert all(x==ref[w]for w,x in spin.items())and all(spin[w]==x for w,x in ref.items())
        O.append(spin)
        add(Q,linear(multiply(Y[j],spin),2*q[j]))
        add(Q,linear(derivative(spin,neg(j)),-2))
    def Wnorm(A):
        d=Counter()
        for w,v in wick(A).items():
            if not v:continue
            d[len(w)]+=v*v*prod(factorial(h)for h in Counter(w).values())/prod(q[j]for j in w)
        return dict(d)
    H=[Counter()for j in range(len(K))]
    for w,v in wick(Q).items():
        if not v or len(w)>3:continue
        for h,j in enumerate(w):
            z=w[:h]+w[h+1:]
            c=v/sum(q[l]for l in w)
            H[j][z]+=c
            if len(z)==2 and z[0]==neg(z[1]):H[j][()]-=c/q[z[0]]
    halo=[]
    for t in range(2):
        Z=Counter()
        for j,V in enumerate(H):
            R=V.copy()
            add(R,linear(O[j],-2*t))
            Rbar={tuple(sorted(neg(l)for l in w)):v for w,v in R.items()}
            add(Z,multiply(R,Rbar))
        halo.append(Wnorm(Z))
    return Wnorm(L),Wnorm(Q),halo
def run(exe):
    out=[]
    for cut,k in [(1,(0,0,1)),(2,(0,1,1))]:
        a,b,c=witness(cut,k)
        co,r=readkernel(exe,cut,cut)
        s=subprocess.check_output([str(exe.with_name('lift.exe'if os.name=='nt'else'lift')),str(cut),str(cut)])
        z=[]
        for ln in s.splitlines():
            op,*u=ln.split()
            if op==b'u':z.append({0:float(u[0])**2})
            elif int(u[1])==0:z[-1][int(u[0])]=float(u[2])*factorial(int(u[0]))
        err=max(abs(float(h[n])-r[n][j])for j,h in [(1,a),(2,b)]for n in range(1,6))
        hz=max(abs(float(v[n])-x[n])for v,x in zip(c,z)for n in range(5))
        assert err<1.e-10 and hz<1.e-10
        out.append(dict(cut=cut,Q_by_degree={str(n):str(v)for n,v in b.items()},maxerr=err,halo_error=hz))
    return out
if __name__=='__main__':
    if len(sys.argv)>1 and not sys.argv[1].startswith('--'):exe=Path(sys.argv[1])
    else:
        exe=system()
        system('lift',exe.parent)
    data=run(exe)
    print(data)
    if '--write'in sys.argv:
        with (here/'audit.json').open('x')as f:json.dump(data,f,indent=1);f.write('\n')
