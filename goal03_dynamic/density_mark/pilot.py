"""Floating pilot for direct D^- costs with Y^4. Not an interval calculation."""
import json,sys
from pathlib import Path
from functools import cache
from collections import Counter,defaultdict
from math import prod,factorial,exp,lgamma
from itertools import groupby
import numpy as np
from scipy.sparse import coo_matrix
from numpy.polynomial import legendre
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_next'))
import endpoint as z
def read(file):return json.loads((here.parent/file).read_bytes())
frozen=read('density_multiply/checked.json')['if144']
sig,E0,W0=map(float,(frozen['sigma'],frozen['energy'],frozen['weighted']))
Z0=1+sig**2
tau=float(read('local_residual/paired.json')['norm_upper'])
us=read('density_propagate/checked.json')['U']
root=z.legs[:3]
abc=dict(zip(root,'acd'))
D=z.D
h=float(z.h)
m=z.m/1000
def q(k):return z.q(k)/1000
def shape_name(i,s,k):return abc[i]+''.join(abc[t]+str(v)for t,v in s)+'/'+str(k)
def groups():
    Y=defaultdict(list)
    part={n:z.partitions(n)for n in (2,3,4)}
    for name,t in z.tables().items():
        n=len(t[0])-1
        for g,raw in part[n].items():
            if sum(map(len,g))+int(name[0])<=4:continue
            E=tuple(sorted(t for t,l in next(iter(raw))[1]))
            Y[E].append((name,t,g,raw))
    return Y
def stab(E):return tuple(j for j in range(48)if all(z.image(e)[j]==e for e in E))
def orbit(H,S):
    y={tuple(sorted(z.image(k)[j]for k in H))for j in S}
    return min(y),len(y)
def nu(H):
    return prod(factorial(n)/q(k)**n for k,n in Counter(H).items())
def mu(H,E):
    if not E:return [(z.canon(H)[0],1.)]
    k=E[0];x=tuple(sorted(H+(k,)))
    y=mu(x,E[1:])
    if z.neg(k)in H:
        a=list(H)
        a.remove(z.neg(k))
        y+=[(b,c*H.count(z.neg(k))/q(k))for b,c in mu(tuple(a),E[1:])]
    return y
class Nodes:
    def __init__(self,n):
        u,w=legendre.leggauss(n)
        self.u=(1+u)/2
        self.w=w/2
        self.n=n
        self.inv=np.linalg.inv(legendre.legvander(u,n-1))
    @cache
    def cell(self,r,alpha):
        a=[1.]+[0.]*30
        for j in range(len(alpha)):
            rho=-sum(alpha[j:])/D
            for t in range(1,len(a)):a[t]+=rho*a[t-1]
        c=[t/factorial(len(alpha)+j)for j,t in enumerate(a)]
        if not r:return (1-self.u)**len(alpha)*np.polynomial.polynomial.polyval(1-self.u,c)
        return np.exp(-(r-self.u)*sum(alpha)/D)*sum(c)
    @cache
    def ordered(self,low,rates):
        return prod(self.cell(l,tuple(x for j,x in g))
            for l,g in groupby(zip(low,reversed(rates)),key=lambda t:t[0]))
    @cache
    def transfer(self,R,prev):
        rows=[]
        for v in self.u:
            if prev:w=v*self.u;d=v
            else:w=v+(1-v)*self.u;d=1-v
            L=legendre.legvander(2*w-1,self.n-1)@self.inv
            rows.append((self.w*d*np.exp(-R*(w-v+prev)))@L)
        return np.asarray(rows)
    def project(self,E,system):
        X={};Y={};i=[];j=[];v=[];A=[];hist={};degree=[]
        S=stab(E)
        for name,t,g,raw in system:
            n=len(g)-1
            for r,H in z.incidence(name,t,g).items():
                row=len(A);T=defaultdict(lambda:np.zeros(self.n))
                for H0,c in H.items():
                    if not c:continue
                    for U,wt in z.wick(H0):
                        if U not in Y:
                            a,d=orbit(U,S)
                            if a not in X:X[a]=len(X);degree.append(d)
                            Y[U]=X[a]
                        i.append(row);j.append(Y[U]);v.append(float(c*wt))
                for (p,early,low,off,u),wt in raw.items():
                    assert E==tuple(sorted(k for k,_ in early))
                    x=off+sum((p-l)*z.q(k)for k,l in early)
                    y=u+sum(z.q(k)for k,l in early)
                    T[p,early]+=float(wt)*1e6*h**(n-1)*np.exp((x+self.u*y)/D)*self.ordered(low,r)
                    hist.setdefault((p,early),len(hist))
                A.append(T)
        C=np.zeros((len(hist),self.n,len(A)))
        for row,t in enumerate(A):
            for tag,x in t.items():C[hist[tag],:,row]+=x
        M=coo_matrix((v,(i,j)),shape=(len(A),len(X))).tocsr()
        V=(M.T@C.reshape(-1,len(A)).T).T.reshape((len(hist),self.n,len(X)))
        z.wick.cache_clear()
        return tuple(X),np.asarray(degree),{tag:V[r] for tag,r in hist.items()},M.shape
    def reverse(self,E,X,A,check=True):
        end=np.zeros(len(X))
        marks=defaultdict(lambda:np.zeros((self.n,len(X))))
        total=np.zeros(len(X))
        for (p,early),a in A.items():
            R0=sum(z.q(k)for k,l in early)/D
            off0=sum(z.q(k)*(p-l)for k,l in early)/D
            end+=(self.w*np.exp(-off0-self.u*R0))@a
            total+=self.w@a
            for l in range(p+1):
                R=sum(z.q(k)for k,t in early if t<=l)/D
                off=sum(z.q(k)*(l-t)for k,t in early if t<=l)/D
                d=h*exp(-off)
                for j,(k,t)in enumerate(early):
                    if t>l:continue
                    rem=tuple(sorted((b,max(r-l,0))for a0,(b,r)in enumerate(early)if a0!=j))
                    if any(r for b,r in rem):marks[k,rem,p-l]+=d*(-np.expm1(-R))/R*a
                    else:
                        marks[k,rem,p-l]+=d*(self.transfer(R,False)@a)
                        if p>l:marks[k,rem,p-l-1]+=d*(self.transfer(R,True)@a)
        tol=np.max(abs(total-end-sum(q(k)*(self.w@v)for (k,s,l),v in marks.items())))
        assert tol<1e-7,tol
        M=Counter()
        if check:
            for x,u in zip(X,end):
                for b,w in mu(x,E):M[b]+=u*w
        return M,dict(marks),tol
def gain(k,a):
    L=9*sum(map(abs,k))+m*max(map(abs,k))
    return max(0,a*(2*40.497-(4*(1-a)-2*.68261479)*L))
@cache
def shift(i,s,k,a,l):
    g=a-len(s)/l
    t=k+1
    W=0
    for u in sorted(set(b for _,b in s),reverse=True):
        K=z.total((i,)+tuple(x for x,y in s if y<=u))
        W+=h*(t-u)*gain(K,g)
        v=Counter(x for x,y in s if y==u)
        b=sum(v.values())
        for j,d in v.items():W+=lgamma(1+d*l/(2*b))*b/l-d*.5*np.log(q(j))
        g+=b/l
        t=u
    return exp(W+h*t*gain(i,a))
def price(N,key,A):
    i,s,k=key
    def choose(options):
        pairs=[(a,l,c)for a,c in options for l in (range(12,117,4) if s else [12]) if a>len(s)/l]
        P=np.asarray([1/(a-len(s)/l)-1 for a,l,c in pairs])
        T=(P[:,None]**np.arange(A.shape[0]))@A
        B=np.sqrt(np.maximum(T,0))@N.w
        M=np.asarray([c*shift(i,s,k,a,l)for a,l,c in pairs])
        return float((M*B).min())
    ui=us[root.index(i)]
    return [choose([(.5,1)]),choose([(.25,1)]),choose([(.5-1/t,float(ui[str(t)]))for t in range(6,49,2)])]
def price4(N,X,deg,marked):
    V=np.asarray([nu(x)/d for x,d in zip(X,deg)])
    M=np.arange(6)[:,None]==np.asarray(list(map(len,X)))[None,:]
    C=M*V
    out={}
    for tag,H in marked.items():
        B=C@(H*H).T
        A=np.zeros((10,N.n))
        for j,c in [(0,3/m**2),(2,6/m),(4,1.)]:A[j:j+6]+=B*factorial(j)*c**2/m**j
        out[shape_name(*tag)]=price(N,tag,A)
    return out
def final(t):
    L=np.asarray([sum([np.array(v)for k,v in t.items()if k[0]==b],np.zeros(3))for b in 'acd']).T
    d=np.array([6,24,12]);k=np.array([9,45,18])
    x=4*k/(k+m)**2
    A,T,U=L
    tot=[min((E0*sum(A*A/d))**.5,(W0*sum(A*A/d/x))**.5),Z0**.25*tau*sum(T*T/d)**.5,sum(U)*Z0**.5]
    return dict(units=L.tolist(),costs=tot,total=sum(tot))
def run(n,verbose=True):
    N=Nodes(n)
    rows=groups()
    M=Counter();fees={};gr={};maxerr=0.
    for E,t in sorted(rows.items(),reverse=True,key=lambda x:len(x[0])):
        X,d,A,shape=N.project(E,t)
        K,H,err=N.reverse(E,X,A)
        maxerr=max(maxerr,err)
        M.update(K)
        cost=price4(N,X,d,H)
        assert not fees.keys()&cost.keys()
        fees.update(cost)
        name=''.join(abc[i]for i in E)
        gr[name]=dict(matrix=shape,histories=len(A),marked=len(H),**final(cost))
        if verbose:print(name,shape,len(A),len(H),final(cost)['costs'],flush=True)
    modes=tuple(sorted(z.modes))
    cmp={tuple(modes[i]for i in bytes.fromhex(word)):(int(a)+int(b))*.5e6/z.grid for word,a,b in read('density_next/coeff.json')}
    maxdiff=max(abs(M[k]-cmp.get(k,0))for k in M.keys()|cmp.keys())
    assert maxdiff<1e-6,maxdiff
    data=dict(nodes=n,grid='1e-6',pilot=True,max_endpoint_difference=maxdiff,
        max_reverse_difference=maxerr,groups=gr,summary=final(fees),shape_fees=fees)
    return data
if __name__=='__main__':
    n=int(sys.argv[1])if len(sys.argv)>1 else 10
    data=run(n)
    print(data['max_endpoint_difference'],data['max_reverse_difference'],data['summary'])
    f=here/f'pilot{n}.json'
    if '--write'in sys.argv:f.open('x').write(json.dumps(data,indent=1)+'\n')
    elif f.exists():assert abs(json.loads(f.read_bytes())['summary']['total']-data['summary']['total'])<1e-8
