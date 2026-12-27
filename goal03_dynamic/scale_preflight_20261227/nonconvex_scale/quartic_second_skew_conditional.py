"""Shared mixed symmetric/skew Gaussian conditional Wick polynomial.
Compute full conditional response with time-pattern batching; no physical response claim."""
from quartic_cross_generator import *
from quartic_gaussian_weak_response import f1,f2,rate
from scipy.sparse import csr_matrix
from functools import lru_cache
from itertools import combinations
def contracts(d):
    allout=[]
    for P in d:
        z=defaultdict(lambda:defaultdict(float))
        for w,val in P.items():
            for j in range(len(w)+1):
                for sel in combinations(range(len(w)),j):
                    a=tuple(sorted(N-1-w[k]for k in sel));b=tuple(w[k]for k in range(len(w))if k not in sel)
                    z[a][b]+=val*np.prod([1/q[w[k]]for k in sel])*np.prod([factorial(m) for m in Counter(a).values()])
        allout.append({k:tuple((w,c)for w,c in p.items()if abs(c)>1e-25)for k,p in z.items()})
    return allout
class Operator:
    def __init__(self):
        self.D=[contracts(x)for x in build()[:3]]
    @lru_cache(maxsize=20000)
    def act(self,kind,w):
        out=defaultdict(float);T=self.D[kind]
        for j,k in enumerate(w):
            rem=w[:j]+w[j+1:]
            mx=2 if kind<2 else 3
            for n in range(min(mx,len(rem))+1):
                for sel in combinations(range(len(rem)),n):
                    a=tuple(rem[i]for i in sel);b=tuple(rem[i]for i in range(len(rem))if i not in sel)
                    for u,c in T[k].get(a,()):
                        out[tuple(sorted(u+b))]+=c
        return tuple((u,c)for u,c in out.items()if abs(c)>1e-25)
    @lru_cache(maxsize=100000)
    def mul(self,w,k):
        out=defaultdict(float);out[tuple(sorted(w+(k,)))]+=1
        for j,i in enumerate(w):
            if i+k==N-1:out[w[:j]+w[j+1:]]+=1/q[k]
        return tuple(out.items())
    def mult(self,P,k):
        out=[]
        for p in P:
            a={}
            for w,v in p.items():
                for u,c in self.mul(w,k):
                    if u in a:a[u]+=c*v
                    else:a[u]=c*v
            out.append(a)
        return out
    def prop(self,P,gaps):
        if not np.any(gaps):return P
        d=np.asarray(gaps);m=len(d);dt=.004*d
        # cache each time vector of kernels per q-rate tuple, reused across words
        expc={};k1={};k2={}
        def E(a):
            if a not in expc:expc[a]=np.exp(-a*dt)
            return expc[a]
        def F1(a,b):
            K=tuple(sorted((a,b)))
            if K not in k1:
                z=abs(a-b);k1[K]=dt*np.exp(-min(a,b)*dt)if z<1e-8 else np.exp(-min(a,b)*dt)*(-np.expm1(-z*dt))/z
            return k1[K]
        def F2(a,b,c):
            K=tuple(sorted((a,b,c)))
            if K not in k2:k2[K]=np.array([f2(*K,int(j))for j in d])
            return k2[K]
        out=[{}for _ in range(4)]
        def add(l,w,x):
            if w in out[l]:out[l][w]+=x
            else:out[l][w]=x.copy()
        for l,p in enumerate(P):
            for w,v in p.items():
                a=rate(w);add(l,w,v*E(a))
                if l==0:
                    for k in [0,1]:
                        for u,c in self.act(k,w):
                            b=rate(u);add(k+1,u,v*c*F1(a,b))
                            for z,cc in self.act(1-k,u):add(3,z,v*c*cc*F2(a,b,rate(z)))
                    for u,c in self.act(2,w):add(3,u,v*c*F1(a,rate(u)))
                elif l in [1,2]:
                    for u,c in self.act(2-l,w):add(3,u,v*c*F1(a,rate(u)))
        return out
    def batch(self,seq,gaps):
        P=[{():np.ones(len(gaps))},{},{},{}]
        for j,k in enumerate(seq):
            P=self.mult(P,k)
            P=self.prop(P,np.array(gaps)[:,j])
        return P[3]
def tasks():
    rows=json.loads((here/'quartic_camera_stationarity_basis.json').read_text())['orbits']
    D=defaultdict(lambda:defaultdict(lambda:defaultdict(float)))
    def add(ks,ts,j,c):
        if not ks:return
        a=sorted(zip(ts,ks),reverse=True);seq=tuple(k for t,k in a);t=[t for t,k in a]
        gap=tuple(t[i]-t[i+1]for i in range(len(t)-1))+(t[-1],)
        D[seq][gap][j]+=c
    for j,r in enumerate(rows):
        ks=[M.idx[tuple(k)]for k,t in r];T=[t for k,t in r];R=[max(T)-t for t in T]
        for t,sgn in [(T,.5),(R,-.5)]:
            add(ks,t,j,sgn)
            for i,k in combinations(range(4),2):
                if ks[i]+ks[k]!=N-1:continue
                rem=[l for l in range(4)if l!=i and l!=k]
                cov=np.exp(-q[ks[i]]*.004*abs(t[i]-t[k]))/q[ks[i]]
                add([ks[l]for l in rem],[t[l]for l in rem],j,-sgn*cov)
    return D
if __name__=='__main__':
    t=time.time();D=tasks();print('sequences',len(D),'patterns',sum(len(v)for v in D.values()),flush=True)
    OP=Operator();print('contract built',time.time()-t,flush=True)
    # one dense time-pattern group for a runtime screen, exact conditional polynomial.
    seq=max(D,key=lambda k:len(D[k]));gaps=list(D[seq]);P=OP.batch(seq,gaps)
    print('largest group',seq,len(gaps),len(P),'elapsed',time.time()-t,flush=True)
    out=dict(scope='shared time-pattern mixed conditional polynomial feasibility, auxiliary control only',sequences=len(D),patterns=sum(len(v)for v in D.values()),largest_sequence=seq,largest_gaps=len(gaps),largest_words=len(P),elapsed=time.time()-t)
    (here/'quartic_second_skew_conditional.json').write_text(json.dumps(out,indent=2)+'\n')
