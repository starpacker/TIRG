"""Independent Cartesian partial derivatives, multiplied with Gaussian Wick contractions."""
from energy import *
from itertools import permutations,combinations
from functools import cache
from collections import Counter
from math import factorial,prod
import tempfile,os,gzip,hashlib,struct
base=here.parent/'density_middle'
modes=tuple(Q)
num={x:i for i,x in enumerate(Q)}
zero=(0,0,0)
def plus(*v):return tuple(sum(t)for t in zip(zero,*v))
def opp(k):return tuple(-t for t in k)
def inner(i,j):return sum(x*y for x,y in zip(i,j))
swap=[bytes.maketrans(bytes(range(123)),bytes(num[tuple(t[a]*b for a,b in zip(P,M))]for t in modes))
      for P in permutations(range(3))for M in product([-1,1],repeat=3)]
def action(word):
    return {bytes(sorted(word.translate(g)))for g in swap}
@cache
def canon(t):
    return min(action(bytes(num[a]for a in t)))
def inputs():
    A=(3,0,0);B=(2,2,1);C=(0,-2,-1);D=(-1,0,0);Z=zero
    assert plus(B,C,D,D)==Z
    X=[(B,C,D,D,A,opp(A)),(Z,)*6,(B,opp(B))*3,(A,opp(A),A,opp(A),Z,Z),
       (A,(-1,-1,0),(-2,1,0),C,opp(C),Z)]
    for n in (6,7,8):
        arr=[tuple(sorted(t+(Z,)*(n-6)))for t in X]
        if n==7:
            arr.extend([tuple(sorted((B,C,D,D,A,(-1,-1,0),(-2,1,0)))),
                    tuple(sorted((A,(-1,-1,0),(-2,1,0))+2*(B,opp(B))))])
        if n==8:
            arr.extend([tuple(sorted(2*(B,C,D,D))),tuple(sorted((A,opp(A))*4))])
        assert all(len(t)==n and plus(*t)==Z for t in arr)
        yield n,arr
def frow(H):
    # Ordinary product rule on normalized Wick polynomials in the original
    # labels. Each ordered quadratic or cubic has all labelled cross pairings.
    n=len(H)
    out=Counter()
    def charge(u,c):
        assert len(u)==6 and plus(*u)==zero
        out[canon(tuple(sorted(u)))]+=c
    for a,i in enumerate(H):
        R=H[:a]+H[a+1:]
        if n==6:charge(R+(i,),lin)
        if n==7 and i==zero:charge(R,bias)
        for j0,j in enumerate(R):
            T=R[:j0]+R[j0+1:]
            if n==6:
                # Pick the matching one of three cubic slots, independent
                # ordered pair for the other two, and 1/q for the contraction.
                for u in modes:
                    v=plus(i,j,opp(u))
                    if v in Q:charge(T+(u,v),-F(3,6)/Q[j])
            if n==7:
                v=plus(i,j)
                if v in Q:charge(T+(v,),2*(-F('.412')-F('.18')*inner(opp(j),v))/Q[j])
            if n==8:
                if i==opp(j):charge(T,lin/Q[j])
                for l,k in enumerate(T):
                    v=plus(i,j,k)
                    if v not in Q:continue
                    # j,k are ordered; pick 3 choose 2 slots.
                    charge(T[:l]+T[l+1:]+(v,),-F(3,6)/(Q[j]*Q[k]))
    return out
def native():
    # The native code is accessed only at its public interface. All expected
    # values above use physical q and mode vectors independently.
    sys.path.insert(0,str(base))
    import run6 as run
    S=10**18
    assert run.c.X==modes or tuple(run.c.X)==modes
    assert all(run.c.q[i]==Q[k]*500 for i,k in enumerate(modes))
    assert set(run.c.trans)==set(swap)
    assert run.c.S.lin==lin and run.c.S.bias==bias and run.S==S
    assert run.record.format=='<8s16s'
    with tempfile.TemporaryDirectory(prefix='m6-independent-') as tmp:
        api=run.compile_at(Path(tmp))
        try:
            run.init(api)
            data={}
            for n,words in inputs():
                outputs=0;maxrad=0;maxratio=F()
                for j,H in enumerate(words):
                    expected=frow(H)
                    raw=bytes(num[k]for k in H)
                    for x in [(-1)**j*(2**95-7-j),(-1)**(1+j)*(10**18+1+j),-1]:
                        # Include tiny signs, mixed signs, and values near
                        # the signed 95-bit limits of the public precondition.
                        z=run.emit(api,struct.pack('<8s16s',raw,x.to_bytes(16,'little',signed=True)),n)
                        for u in set(z)|set(expected):
                            v,e,w=z.get(u,(0,0,0))
                            err=max(abs(r*expected[u]-v)for r in (x,x+2))
                            assert err<=e,(H,u,err,e)
                            if e:maxratio=max(maxratio,err/e)
                            maxrad=max(maxrad,e)
                        outputs+=len(z)
                data[str(n)]=dict(words=len(words),calls=3*len(words),coeffs=outputs,
                                  max_radius=maxrad,max_ratio=up(maxratio))
            api.release6()
            return data
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def compressed():
    record=struct.Struct('<6s2x16sQQ')
    check=json.loads((base/'checked.json').read_bytes())
    data=gzip.decompress((base/'rows.gz').read_bytes())
    assert hashlib.sha256(data).hexdigest()==check['sha256']
    q=[int(Q[x]*500)for x in modes]
    prev=None
    W=Counter()
    n=Counter()
    hits=max_error=0
    for H,u,e,b in record.iter_unpack(data):
        assert not prev or H>prev
        prev=H
        images=action(H)
        assert H==min(images)and plus(*(modes[i]for i in H))==zero
        x=int.from_bytes(u,'little',signed=True)
        s=abs(x)+e
        f=prod(factorial(k)for k in Counter(H).values())
        orbit=len(images)
        assert 48%orbit==0
        # Aggregate first at identical q-multisets and exact denominator 48.
        W[tuple(sorted(q[i]for i in H))]+=s*s*f*(48//orbit)
        hits+=b;n[H.count(61)]+=1
        max_error=max(max_error,e)
    Y=defaultdict(F);T=F()
    for H,x in W.items():
        v=F(x*500**6,prod(H)*48*10**36)
        T+=v
        Y[H.count(1487)]+=v*500/sum(H)
    X=check['joint']
    assert sum(n.values())==X['terms'] and hits==X['updates']and max_error==X['max_error']
    def close(x,v):
        y=F(x)
        assert (y-F(1,10**21))**2<v<=y*y
    close(X['rms'],T);close(X['negative'],sum(Y.values()))
    for j,v in Y.items():
        count,val=X['by_zero'][str(j)]
        close(val,v);assert count==n[j]
    return dict(rows=sum(n.values()),updates=hits,rms=up(root(T)),negative=up(root(sum(Y.values()))),
        distinct_spectra=len(W),max_radius=max_error)
if __name__=='__main__':compare(dict(native=native(),artifact=compressed()),'independent.json')
