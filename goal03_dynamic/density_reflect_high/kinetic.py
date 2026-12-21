"""Weighted exact rank-momentum energy of the last unknown forcing in L2 time."""
from lag_cost import *
from scipy.sparse import coo_matrix
def load(prefix):
    a=np.load(folder/(prefix+'.npz'))
    return {(s,m):sum(a[k+str(m)]for k in row)for s,row in
        [('a',('a','ac','dac')),('d',('d','dc','ddc'))] for m in range(6,10)}
def sq(k):return sum(int(y)**2 for y in k)
def rep(k):return tuple(sorted(map(abs,k)))
@cache
def transfer():
    L=defaultdict(Counter)
    codep=f.ix@np.array([1,17,289])
    for (P,R),v in f.vertices().items():
        u=tuple(int(y)for y in f.ix[list(P)].sum(axis=0))
        if rep(u)!=u:continue
        def perm(x):return factorial(len(x))//prod(factorial(h)for h in Counter(x).values())
        L[len(P),len(R),u][sum(int(K[k])for k in P),sum(int(K[k])for k in R)]+=v*v/(perm(P)*perm(R))
    return L
def lower(m,v):
    if not m:return 0 if not sq(v)else 10000
    return sum(m*u*u+j*(2*u+1)for t in v for u,j in [divmod(abs(t),m)])
class Kinetic:
    def __init__(self,i,negative=True):
        A={};C={};I={};G={};B={};O={}
        rows=[];cols=[];vals=[]
        i=rep(i)
        for (a,b,p),blocks in transfer().items():
            for m in range(6,10):
                ell=m-a;n=ell+b
                start=lower(ell,tuple(x-y for x,y in zip(p,i)))
                scale0=factorial(m)*factorial(n)/factorial(ell)**2
                for h in range(start,9*ell+1,2):
                    for (u,v),w in blocks.items():
                        K1=h+u;K2=h+v
                        if not K1 or not K2:continue
                        x=A.setdefault((m,K1),len(A))
                        l=C.setdefault((x,a,b),len(C))
                        s=I.setdefault((l,h,p),len(I))
                        g=G.setdefault((n,K2),len(G))
                        r=B.setdefault((g,a,b),len(B))
                        t=O.setdefault((r,h,p),len(O))
                        rows.append(s);cols.append(t)
                        vals.append(sqrt(w*scale0/(n*2.974+9*K2 if negative else 1.)))
        self.A=A;self.out=G
        self.cx=np.array([q[0]for q in C])
        self.ix=np.array([q[0]for q in I])
        self.by=np.array([q[0]for q in B])
        self.oy=np.array([q[0]for q in O])
        self.M=coo_matrix((vals,(rows,cols))).tocsr()
    def screen(self,d,N=35):
        E=np.array([d[m][K1-1]for m,K1 in self.A])
        M=self.M
        def norm(y,k):return np.maximum(1.e-120,np.sqrt(np.bincount(k,y*y)))
        def weight(z,k):return np.bincount(k,z)
        def step(x):
            u=M.T@x
            w=norm(u,self.oy)
            a=weight(w,self.by)
            y=u*(a[self.by]/w)[self.oy]
            v=M@y
            z=norm(v,self.ix)
            return v,z,np.maximum(1e-110,v*(E[self.cx]/z)[self.ix]),w,a,y
        x=np.ones(M.shape[0])
        for _ in range(N):_,_,x,_,_,_=step(x)
        v,z,_,w,a,y=step(x)
        c=np.zeros(len(self.cx));np.maximum.at(c,self.ix,v/x)
        charge=weight(c,self.cx)@np.square(E)
        return sqrt(charge),np.linalg.norm(a)
def run(prefix='pre'):
    w=load(prefix);N=f.Nodes(10)
    t=f.h*(np.arange(3)[:,None]+N.u).reshape(-1)
    weight=np.tile(N.w,3)
    data={}
    for i in f.root:
        s=f.abc[i]
        if s=='c':continue
        mat=Kinetic(i)
        for b,eta in [(40.497,.68261479),(43.27802432937124,.632310375)]:
            d={m:np.sqrt(w[s,m]**2@(weight*np.exp(2*b*t)))for m in range(6,10)}
            y=mat.screen(d)
            e=(2*(1-eta)*f.h)**(-.5)
            val=np.array(y)*e
            print(s,b,len(mat.M.data),val,flush=True)
            if s not in data or data[s]['upper']>val[0]:data[s]=dict(b=b,eta=eta,upper=val[0],diagnostic=val[1])
    return data
if __name__=='__main__':
    zt=run()
    if '--store'in sys.argv:
        with (folder/'kinetic.json').open('x',encoding='ascii')as out:json.dump(zt,out,indent=1);out.write('\n')
