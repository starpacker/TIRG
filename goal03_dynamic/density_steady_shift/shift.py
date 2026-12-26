"""Physical centred zero-mode coefficients and white nonzero jets for the original camera A."""
from pathlib import Path
import sys,json,math
from fractions import Fraction as F
from functools import cache
from collections import Counter,defaultdict
from itertools import product
import numpy as np
here=Path(__file__).resolve().parent
sys.path[:0]=[str(here.parent/f'density_{a}')for a in ('mh_gate','hodge_second','steady_exc')]
import jet
import space
import forms
from jet import w,q,idx,sub,add,value,root,coeff
t0=list(map(int,next(space.angles())[0]))
O=frozenset(t0)
Q=[1/x for x in q]
def flip(i):return (i+60)%122+1 if i else 0
def norm(x):return sum(i*i for i in x)
def cam():return tuple(t0)
def active(t,i,j):
    a,b,c=(w[h]for h in (i,j,t))
    return 2*forms.P(c,(a,b))
@cache
def trimer(t,I):
    i,j,k=I
    ordinary=F(0) if set(I)<=O else -F(1,6)
    return ordinary,ordinary,ordinary+2*forms.P(w[t],tuple(w[h]for h in I))
def x3(t,i,j,k):
    if t in t0[:3]:return trimer(t,tuple(sorted((i,j,k))))
    return trimer(flip(t),tuple(sorted((flip(a)for a in (i,j,k)))))
def x2(t,i,j):
    assert i not in O or j not in O
    a,b=(coeff(t,i,j,z)for z in (0,1))
    return a,b,b+active(t,i,j)
def x1(t):
    a=F('.425')+sum(z for i,z in enumerate(Q)if i not in O)/2
    b=a+F('.15')
    c=b-3*sum(Q[i]*(x3(t,t,i,flip(i))[2]-x3(t,t,i,flip(i))[1])for i in range(123))
    return a,b,c
def rows():
    for h,t in enumerate(t0[:3]):
        yield h,0,(t,),x1(t)
        for i,j in product(range(123),repeat=2):
            if i>j:continue
            p=add(w[i],w[j])
            if p==w[t]:
                yield h,int(i==0),tuple(v for v in (i,j)if v),tuple((1+(i!=j))*x for x in x2(t,i,j))
            k=idx.get(sub(w[t],p),-1)
            if k<j:continue
            m=6//math.prod(math.factorial(n)for n in Counter((i,j,k)).values())
            yield h,int(i==0)+int(j==0),tuple(v for v in (i,j,k)if v),tuple(m*x for x in x3(t,i,j,k))
def grams():
    # Each p=i+j has its own column. H_t(ij) = c_t(ij) y_{t-p}, where y0 is set to 1 here.
    tab=defaultdict(lambda:[F(),F(),F()])
    one=[[F()]*3 for k in range(3)]
    for i in range(1,123):
        for j in range(i,123):
            p=add(w[i],w[j]);weight=Q[i]*Q[j]*(1+(i!=j))
            entries=[]
            for h,t in enumerate(t0):
                k=idx.get(sub(w[t],p))
                if k is None:continue
                if k==0:
                    g=x2(t,i,j)
                    if h<3:
                        for s,v in enumerate(x3(t,i,j,k)):one[s][h]+=9*v*v*weight
                else:g=[3*a for a in x3(t,i,j,k)]
                for a,b,c in [*entries,(h,k,g)]:
                    row=tab[h,a,k,b]
                    for s in range(3):row[s]+=weight*g[s]*c[s]
                entries.append((h,k,g))
    return tab,[max(root(v)for v in d)for d in one]
def third():
    result={}
    y=np.array(w)
    for t in t0:
        for i in range(1,123):
            for j in range(1,123):
                k=idx.get(sub(sub(w[t],w[i]),w[j]),0)
                if k<=0:continue
                vals=x3(t,i,j,k)
                result[t,i,j,k]=(vals[0]**2*Q[i]*Q[j]*Q[k],vals[2]**2*Q[i]*Q[j]*Q[k])
    t,i,j,k=np.array(list(result)).T
    a=np.stack((y[t]-y[i],y[t]-y[j],y[t]-y[k]))
    h=((a[:,:,0]+6)*13+a[:,:,1]+6)*13+a[:,:,2]+6
    out=[]
    for s in (0,1):
        v=np.asarray([float(d[s])for d in result.values()])
        r=np.ones(2197)
        for _ in range(50):
            w0=np.bincount(h[0],v*(3*r[h[0]]/r[h].sum(0))**2,minlength=2197)
            r=np.clip(r*(w0.max()/np.maximum(w0,1e-25))**.55,1,1e6)
        r=np.floor(64*r).astype(np.int64)
        grid=10**27
        totals=Counter()
        for m,d in enumerate(result.values()):
            b=list(map(int,h[:,m]))
            z=F(3*int(r[b[0]]),int(r[b].sum()))
            totals[b[0]]+=math.ceil(grid*d[s]*z*z)
        bound=F(max(totals.values()),grid)
        v=math.ceil(root(bound)*1e7+1)/1e7
        assert F(v)**2>bound
        out.append(v)
    return [out[0],out[0],out[1]]
@cache
def table():
    r=list(rows())
    tab,one=grams()
    d3=third()
    assert len(r)<4000 and len(tab)<3000
    a=np.zeros((4000,6),'<i4');b=np.zeros((4000,3),'<f8')
    for n,(h,z,I,g)in enumerate(r):
        a[n,:3]=h,z,len(I)
        a[n,3:3+len(I)]=I
        b[n]=[value(x)for x in g]
    c=np.zeros((3000,4),'<i4');d=np.zeros((3000,3),'<f8')
    for n,(ix,x)in enumerate(tab.items()):
        c[n]=ix;d[n]=[value(v)for v in x]
    fields=[np.array([len(r),len(tab)],'<i4'),a,c,b,d,np.array([root(z)for z in Q]+one+d3,'<f8')]
    return b''.join(z.tobytes()for z in fields)
class Engine:
    def __init__(self):
        self.d,self.clean=space.gcc(here/'shift.c')
        ct=space.ct
        self.d.shiftblock.argtypes=[ct.c_void_p,ct.c_int,ct.c_void_p,ct.c_void_p]
        self.d.shiftblock.restype=None
        self.tab=table()
        assert self.d.shiftsize()==len(self.tab)
    def run(self,z):
        z=np.ascontiguousarray(z,dtype='d')
        out=np.empty((len(z),3,3,9))
        assert z.shape==(len(z),123)
        self.d.shiftblock(self.tab,len(z),z.ctypes.data,out.ctypes.data)
        return out
if __name__=='__main__':
    assert __debug__
    s=table()
    print(len(s),np.frombuffer(s,'<i4')[:2],np.frombuffer(s[-48:],'<f8'))
