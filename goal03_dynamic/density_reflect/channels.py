"""All input ranks share one symmetric output. Positive slice witnesses, exact pricing."""
from charge import *
from insert_price import data
import dual
import numpy as np
from scipy.sparse import coo_matrix
from math import sqrt
class Channels:
    def __init__(self,E,n):
        A={};C={};I={};G={};B={};O={}
        rows=[];cols=[];vals=[]
        for m in range(max(n-3,5),min(n+3,9)+1):
            for (j,K,z),g,d,c,t,hp,w in box(m,n):
                a=m,j,K
                if a not in E:continue
                s=A.setdefault(a,len(A))
                l=C.setdefault((2*s+z,d,c),len(C))
                i=I.setdefault((l,hp),len(I))
                u=G.setdefault(g,len(G))
                r=B.setdefault((u,m,d,t),len(B))
                o=O.setdefault((r,hp),len(O))
                rows.append(i);cols.append(o);vals.append(w)
        self.A=A
        self.E=[E[g]for g in A]
        self.cap=[]
        for m,j,K in A:
            r=(m+1-j)*q0/rate(m+1,K)
            self.cap.append(4*r*(1-r))
        self.cx=np.array([q[0]for q in C])
        self.ix=np.array([q[0]for q in I])
        self.by=np.array([q[0]for q in B])
        self.oy=np.array([q[0]for q in O])
        self.rows=rows;self.cols=cols;self.vals=vals
    def trial(self,N=25):
        E=np.array(self.E,float)
        M=coo_matrix((np.array(self.vals,float)/GRID,(self.rows,self.cols))).tocsr()
        bound=np.array(self.cap,float)
        def norm(y,k):return np.sqrt(np.bincount(k,y*y))
        def weight(z,k):return np.bincount(k,z)
        ifloor=1e-120
        def step(x):
            u=M.T@x
            w=norm(u,self.oy)
            a=weight(w,self.by)
            y=u*np.divide(a[self.by],w,out=np.zeros_like(w),where=w!=0)[self.oy]
            v=M@y
            z=norm(v,self.ix)
            b=np.bincount(self.cx,z,minlength=2*len(E)).reshape(-1,2)
            p=np.minimum(bound,b[:,0]**2/np.maximum(1e-230,(b*b).sum(axis=1)))
            # cap=0 or 1 may create a zero sector. Zero slots with j=m+1 never occur.
            c=np.sqrt(np.c_[E*p,E*(1-p)]).reshape(-1)
            return np.maximum(ifloor,v*np.divide(c[self.cx],z,out=np.ones_like(z)*ifloor,where=z!=0)[self.ix])
        x=np.ones(M.shape[0])
        for _ in range(N):x=step(x)
        return [max(1,int(v*1e146))for v in x]
    def verify(self,x):
        assert len(x)==len(self.ix)and all(type(y)is int and y>0 for y in x)
        ix,oy,cx,by=[v.tolist()for v in (self.ix,self.oy,self.cx,self.by)]
        # M units 1/GRID. W=GRID M^T x. V upper bounds the output-block norms.
        W=[0]*len(oy)
        for i,o,v in zip(self.rows,self.cols,self.vals):W[o]+=v*x[i]
        S=[0]*len(by)
        for a,b in zip(oy,W):S[a]+=b*b
        V=[isqrt(v)+1 for v in S]
        C=[0]*(1+max(by))
        for i,v in zip(by,V):C[i]+=v
        Y=[(w*C[by[a]]+V[a]-1)//V[a]for a,w in zip(oy,W)]
        # Thus sum_{b in g} max_o W[o]/Y[o] <= 1. Positive integer weights.
        U=[0]*len(x)
        for i,o,v in zip(self.rows,self.cols,self.vals):U[i]+=v*Y[o]
        # ceil row price in units GRID^-2.
        prices=[0]*len(cx)
        for a,u,v in zip(ix,U,x):prices[a]=max(prices[a],(u+v-1)//v)
        rates=[0]*(2*len(self.E))
        for a,u in zip(cx,prices):rates[a]+=u
        return sum((v+max(0,u-v)*c)*z for u,v,c,z in zip(rates[::2],rates[1::2],self.cap,self.E))/GRID**2
def result(E,N=25):
    out={}
    for n in range(2,13):
        a=Channels(E,n)
        x=a.trial(N)
        out[n]=root(a.verify(x))
        print(n,len(a.rows),len(x),ceil6(out[n]),flush=True)
    return Counter(out)
def run():
    E,digest=data()
    n=result(E)
    t=Counter({i:F(v)for i,v in enumerate(['1.1815','.623','2.943','1.571','1.393'],6)})
    return dict(energy_sha256=digest,negative={str(i):ceil6(x)for i,x in n.items()},
                marked=dual.price(n),joint=dual.price(n+t))
if __name__=='__main__':
    ans=run()
    print(ans['marked']['total'],ans['joint']['total'])
    target=here/'channels.json'
    if '--store'in sys.argv:
        with target.open('x',encoding='ascii')as f:json.dump(ans,f,indent=1);f.write('\n')
    elif target.exists():
        old=json.loads(target.read_bytes())
        for x in ('marked','joint'):assert abs(F(ans[x]['total'])-F(old[x]['total']))<F(1,10**6)
