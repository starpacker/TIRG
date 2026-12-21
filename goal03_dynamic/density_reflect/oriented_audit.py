"""Independent Wick test for the low-rank directional C arrays on fixed words."""
from audit import drift,neg,Q,add,F,Counter,prod,fac
from directed import idx,f,sym,library,np
from functools import cache
from pathlib import Path
import sys,json
base=Path(__file__).resolve().parent
@cache
def closed(h):
    words={tuple(sorted(int(g[i])for i in h))for g in sym}
    return min(words),len(words)
def test(m,a):
    x=(1,0,0);c=(1,2,0);d=(-1,-1,0);z=(0,0,0)
    A=(x,c,d,d)+(z,)*(m-3)
    V=(F(1),F(1,3),F(-1,8),F(5,7))+(F(0),)*(m-3)
    lam=sum(Q[t]for t in A)
    mean=sum(Q[t]*v for t,v in zip(A,V))/lam
    T=[2*mean-v for v in V]
    Y=Counter()
    assert not a.begin()
    for k,(i,v,w)in enumerate(zip(A,V,T)):
        H=A[:k]+A[k+1:]
        key=m<<56
        for j,y in enumerate(H):key|=idx[y]<<(7*j)
        record=np.array([(key,float(v))],dtype='u8,f8')
        assert a.collect(record.ctypes.data,1,m,idx[i])>0
        def multiply(h,g,b,k):
            if len(b)>1:return
            if not g:
                I=tuple(sorted(idx[t]for t in h+b))
                Y[closed(I)[0]]+=k
                return
            y=neg(g[0])
            multiply(h,g[1:],b+(g[0],),k)
            if y in h:
                t=h.index(y)
                multiply(h[:t]+h[t+1:],g[1:],b,k*h.count(y)/Q[y])
        for g,b in drift(i):
            if len(g)>=2 and sum(neg(j)in H for j in g)<len(g)-1:continue
            multiply(H,g,(),w*b)
    out=np.zeros(20)
    assert a.stats5(m,out.ctypes.data,1)>0
    a.cleanup5()
    squared=Counter()
    for row,v in Y.items():
        if len(row)>m:continue
        if not row:squared[0]=v;continue
        W=[Q[f.ms[t]]for t in row]
        weight=prod(fac(t)for t in Counter(row).values())/(prod(W)*closed(row)[1])
        squared[len(row)]+=v*v*weight/sum(W)
    target=np.array([float(squared[j])for j in range(m+1)])
    observed=out[10:11+m]
    np.testing.assert_allclose(observed,target,rtol=2e-10,atol=1e-21)
    return dict(low_exact=[str(squared[j])for j in range(m+1)],native=observed.tolist())
if __name__=='__main__':
    with library()as a:result={str(i):test(i,a)for i in range(3,6)}
    print(result)
    path=base/'oriented_audit.json'
    if '--store'in sys.argv:
        with path.open('x',encoding='ascii')as f:json.dump(result,f,indent=1);f.write('\n')
    else:
        old=json.loads(path.read_bytes())
        for i,x in result.items():assert x['low_exact']==old[i]['low_exact']
