"""Tests in ordered real-field covariance conventions for the seventh-rank block."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_middle_check'))
from independent import modes,num,swap,plus,Q,zero,F,up,root,inputs,inner,opp,canon,bias,lin
from receipt7 import compare
from math import prod,factorial
from collections import Counter
import tempfile,os,struct
sys.path.insert(0,str(here.parent/'density_seven'))
import prop
def cases():
    A=(3,0,0);B=(0,-2,-1);C=(2,2,1)
    V=(2,0,0)
    for n,words in inputs():
        X=list(words)
        X.append((V,opp(V),zero,A,opp(A))+(zero,)*(n-5))
        X.append(((1,-1,1),(-1,1,-1))*(n//2)+(zero,)*(n%2))
        X.append((C,B,opp(V),C,B,opp(V))+(zero,)*(n-6))
        # Noncanonical order and a generic signed permutation are both legal.
        X.append(tuple(modes[swap[-1][num[k]]]for k in X[-1][::-1]))
        yield n,X
def direct(H):
    G=Counter()
    def take(A,c):
        assert len(A)==7 and plus(*A)==zero
        G[canon(tuple(sorted(A)))]+=c
    for a,i in enumerate(H):
        V=H[:a]+H[a+1:]
        if len(H)==6:
            for j in modes:
                k=plus(i,opp(j))
                if k in Q:take(V+(j,k),-F('.412')-F('.18')*inner(j,k))
        if len(H)==7:
            take(H,lin)
            for b,k in enumerate(V):
                R=V[:b]+V[b+1:]
                for j in modes:
                    t=plus(i,k,opp(j))
                    if t in Q:take(R+(t,j),-F(3,6)/Q[k])
        if len(H)==8:
            if i==zero:take(V,bias)
            for b,k in enumerate(V):
                j=plus(i,k)
                if j in Q:take(V[:b]+V[b+1:]+(j,),2*(-F('.412')-F('.18')*inner(opp(k),j))/Q[k])
    return G
def verify(api):
    assert tuple(prop.c.X)==modes and set(prop.c.trans)==set(swap)
    assert prop.S==10**18 and prop.c.S.lin==lin and prop.c.S.bias==bias
    assert all(Q[k]*500==prop.c.q[j]for j,k in enumerate(modes))
    out={}
    for n,T in cases():
        mx=F();rows=0;updates=0
        for j,H in enumerate(T):
            y=direct(H)
            for x in [(-1)**j*(2**95-9-j),(-1)**(j+1)*(10**18+j+5),-1]:
                prop.start(api)
                inp=struct.pack('<8s16s',bytes(num[t]for t in H),x.to_bytes(16,'little',signed=True))
                size=prop.put(api,inp,n)
                items=list(prop.emit7(api,size))
                Z={w:(int.from_bytes(c,'little',signed=True),e,r) for v in items for w,c,e,r in struct.iter_unpack('<7sx16sQQ',v)}
                assert len(Z)==size
                price=prop.evaluate(items)
                B=F();C=F()
                for w in set(Z)|set(y):
                    a,e,b=Z.get(w,(0,0,0))
                    err=max(abs(r*y[w]-a)for r in (x,x+2))
                    assert err<=e
                    if e:mx=max(mx,err/e)
                    updates+=b
                    stabilizer=sum(bytes(sorted(w.translate(g)))==w for g in swap)
                    q=[Q[modes[t]]for t in w]
                    v=F((abs(a)+e)**2*stabilizer*prod(factorial(k)for k in Counter(w).values()),48*10**36)/prod(q)
                    B+=v;C+=v/sum(q)
                for k,t in [('rms',B),('negative',C)]:
                    v=F(price[k])
                    assert (v-F('1e-22'))**2-F(len(Z),10**42)<=t<=v*v
                rows+=len(Z)
                api.done7()
        out[str(n)]=dict(words=len(T),calls=3*len(T),rows=rows,updates=updates,max_error_ratio=up(mx))
    return out
def run():
    with tempfile.TemporaryDirectory(prefix='tirg-q7test-') as d:
        api=prop.load7(Path(d))
        try:return verify(api)
        finally:
            api.done7()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
if __name__=='__main__':compare(run(),'native.json')
