"""Unordered signed coefficients of R in the 03R.16 comparison."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'p_wick'))
from kernels import (np,F,S,K,Q,XYZ,code,ids,meter,boxed,e0,A,B,zero,one,two,timesq,
                     factorial,prod,comb,combinations,representatives,orbit,cache,ceil,json)
from math import isqrt
from collections import Counter
assert __debug__
U=10**16

def up(x):
    if not x:return F()
    return F(1+isqrt(ceil(x*U*U)-1),U)
def out(x,low=False):
    j=x*U//1 if low else ceil(x*U)
    return f'{j//U}.{j%U:016d}'

@cache
def prefixes(d):
    # All nondecreasing prefixes of length d, including repeated modes.
    if d==1:
        return np.arange(123,dtype=np.int8)[None,:],code.astype(np.int32)
    p,a=prefixes(d-1)
    counts=123-p[-1].astype(np.int32)
    length=comb(122+d,d)
    assert counts.sum()==length
    t=122+np.arange(1,length+1,dtype=np.int32)-np.repeat(np.cumsum(counts,dtype=np.int32),counts)
    assert t.min()==0 and t.max()==122
    w=np.empty((d,length),dtype=np.int8)
    w[:-1]=np.repeat(p,counts,axis=1)
    w[-1]=t
    return w,np.repeat(a,counts)+code[t].astype(np.int32)

def words(i,n):
    if not n:
        assert i==61
        return np.empty((0,1),dtype=np.int64)
    if n==1:return np.array([[i]],dtype=np.int64)
    p,a=prefixes(n-1)
    t=ids[code[i]-a]
    keep=np.flatnonzero((t<123)&(t>=p[-1]))
    w=np.vstack((p[:,keep],t[keep]))
    assert np.all(np.diff(w,axis=0)>=0) and np.all(XYZ[w].sum(axis=0)==XYZ[i])
    return w

def atom(i,w):
    # Symmetric kernel per ordered word. No whitening at this stage.
    n,l=w.shape
    if n==0:return boxed(e0)
    if n==1:return -A(i,i).mul(2*meter(i),5)+timesq(zero(i),i)
    if n==2:
        x,y=w
        return -A(i,x,y).mul(meter(i),5)+(timesq(one(i)[x],x)+timesq(one(i)[y],y)).mul(1,2)
    if n==3:
        x,y,z=w
        h=two(i)
        ans=0
        for a,b,d in ((x,y,z),(y,z,x),(z,x,y)):
            ans=ans+timesq(h[a,b]+h[b,a],d)
        return -A(i,x,y,z).mul(2*meter(i),15)+ans.mul(1,6)
    assert n in (4,5)
    ans=0
    for u in ([1,2] if n==4 else [2]):
        total=0
        for selected in combinations(range(n),u):
            a,b=w[list(selected)],w[[l for l in range(n) if l not in selected]]
            k=ids[code[i]-code[a].sum(axis=0)]
            coeff=A(i,k,*a)*A(k,*b)
            total=total+coeff.mul(Q[b].sum(axis=0),500*len(b))
        ans=ans+total.mul(1,comb(n,u))
    return ans

def power(i,w,x):
    n,L=w.shape
    # e = n!^2 K_sym^2 / (prod m! q_i prod q_j).
    # Factorial index and selected Q products are never multiplied as int64.
    if n:
        rep=np.ones(L,dtype=np.int64)
        f=rep.copy()
        for j in range(1,n):
            rep=np.where(w[j]==w[j-1],rep+1,1)
            f*=rep
    else:f=np.ones(L,dtype=np.int64)
    top=U*500**(n+1)*representatives[i]*factorial(n)**2
    den=S*S*int(Q[i])
    lo=0
    hi=[]
    for a,b,d,word in zip(np.atleast_1d(x.l),np.atleast_1d(x.h),f,Q[w].T,strict=True):
        a,b=int(a),int(b)
        q=den*int(d)*prod(map(int,word))
        lo+=top*max(0,a,-b)**2//q
        hi.append((top*max(-a,b)**2+q-1)//q)
    assert sum(hi)*120<2**61
    return lo,np.array(hi,dtype=np.int64),f

def base(fn=None,probe=None):
    moments=[]
    for n in range(6):
        t=l=m=0
        words0=[]
        for i in representatives:
            if not n and i!=61:continue
            w=words(i,n)
            a=atom(i,w)
            lo,hi,f=power(i,w,a)
            if probe:probe(i,n,w,a,f)
            l+=lo
            t+=int(hi.sum())
            m+=w.shape[1]*representatives[i]
            words0.append((i,w,hi))
        assert t*120<2**61
        info=dict(n=n,words=m,energy=[out(F(l,U),True),out(F(t,U))],norm=out(up(F(t,U))))
        print(info,file=sys.stderr,flush=True)
        moments.append(info)
        if fn:fn(n,words0,t)
    return moments

if __name__=='__main__':print(json.dumps(base(),indent=1))
