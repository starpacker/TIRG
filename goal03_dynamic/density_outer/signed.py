"""Selected degree-9 and 10 columns with signed low-frequency projection."""
from outer import *
import numpy as np
from hashlib import sha256
from zlib import crc32
from struct import Struct
from itertools import permutations,product
from collections import defaultdict
from time import monotonic
assert __debug__
Q=1<<40
P=10**22
X=10**18
amp=10**18
SM=Struct('<16sqq')
meta=read('density_high/checked')['source']
exact=read('density_high/exact')
ncol=meta['n']
assert ncol==7959 and meta['R']==R and meta['C']=='51/50' and meta['grid']==Q
h=read('density_compensate/energy')
def plans():
    ret={}
    for i in (0,6,10,14,16):
        ret['new'+str(i)]=(F(i,100),F(0),F(h['budgets'][str(i)]))
    t,w,k,u,B=metric()
    ret['old']=(k/t,w/t,B/t)
    # Half of each normalized inequality. Strictly positive addition on all high rows.
    ret['mix']=(F(3,100),w/(2*t),(B/t+F(h['budgets']['6']))/2)
    return ret
def rt(x,level=P):
    return isqrt((level**2*x.numerator)//x.denominator)
def rows():
    src=(here.parent/'density_rise_check'/'candidate3.json').read_bytes()
    assert sha256(src.replace(b'\r\n',b'\n')).hexdigest()=='d9d89d755f3060f7c1e63554cc9955949914f35bb7bc81302b84415ebccf6078'
    inv={x:i for i,x in enumerate(points)}
    g=[bytes.maketrans(bytes(range(123)),bytes(inv[tuple(x[i]*s[i]for i in pmt)]for x in points))for s in product((-1,1),repeat=3)for pmt in permutations(range(3))]
    data={}
    for word,lo,hi in json.loads(src)['rows']:
        H=bytes.fromhex(word);j=len(H);z=H.count(61)
        assert z>=3 and j in (9,10) and sum(W[i] for i in H)==0 and lo<=hi
        A={bytes(sorted(H.translate(g0)))for g0 in g}
        assert H==min(A)
        wt=F(prod(factorial(i)for i in Counter(H).values())*500**j,len(A)*prod(q[i] for i in H)*amp**2)
        v=H.replace(bytes([61]),b'')
        key=(bytes([z])+bytes(i+1 for i in v)).ljust(16,b'\0')
        assert key not in data
        data[key]=(H,j,crc32(v)%128,rate(H),number(H),wt*lo*lo,wt*max(lo*lo,hi*hi),wt*(hi-lo)**2,(-1 if lo<0 else 1))
    assert Counter(len(v[0])for v in data.values())=={9:640,10:1800}
    return data
def columns(space,A):
    assert meta==json.loads((space/'head.json').read_bytes())
    total=n=0;out=defaultdict(list)
    for i in range(128):
        keys={k for k,x in A.items() if x[2]==i}
        raw=(space/f'p{i}').read_bytes()
        n+=len(raw)//32
        for key,k,v in SM.iter_unpack(raw):
            total+=v*v
            if key in keys:
                assert k>0 if A[key][3]<R else k<0
                out[key].append((abs(k)-1,v))
    assert total==meta['norm2'] and n==meta['entries']
    assert all(k in out or v[3]>R for k,v in A.items())
    return out
def dot(A,B):
    result={}
    for name,(k,w,Y)in plans().items():
        x={}
        for tag in (9,10):
            mixed=[0]*ncol
            Cnt=Counter()
            for key,(H,j,_,lam,m,g,h1,h2,sign)in A.items():
                if j!=tag:continue
                a=lam-R
                d=a+(k*lam+w*m if a>0 else 0)
                assert d*a>0
                Cnt['low'if a<0 else 'high']+=g/d
                Cnt['var']+=g/lam
                Cnt['err']+=h2
                if key in B:
                    y=sign*(1 if d>0 else -1)*rt(abs(a)*g/d**2)
                    for i,v in B[key]:mixed[i]+=y*v
                    Cnt['touch']+=1
                    Cnt['below']+=int(a<0)
                elif unreachable(H):Cnt['miss']+=1
            x[tag]=(mixed,Cnt)
        result[name]=x
    return result
def matrix(space):
    m=np.memmap(space/'mat',dtype='<i8',mode='r',shape=(ncol,ncol))
    assert sha256(m).hexdigest()==exact['matrix_sha256']
    return m
def propose(space,words):
    from scipy.linalg.lapack import dposv
    Cvec=np.asarray([[v/(P*Q)for v in c]for c in words],dtype='float64').T
    N=matrix(space)
    G=np.empty(N.shape,dtype='float64',order='F')
    for i in range(0,ncol,128):
        G[i:i+128]=N[i:i+128]
    del N
    G/=Q
    _,x,info=dposv(G,Cvec,lower=1,overwrite_a=1,overwrite_b=1)
    assert info==0 and np.max(np.abs(x))<9
    return [[round(float(v)*X)for v in row]for row in x.T]
def exact_mv(space,psi):
    m=matrix(space)
    v=np.asarray(psi,dtype=np.int64).T
    assert np.max(np.abs(v))<9*10**18
    # All matrix and vector digits are integral; each row is below signed int64.
    level=1<<23
    assert ncol*level**2<2**62
    cols=[v%level,(v//level)%level,v//level**2]
    assert all(np.max(np.abs(a))<level for a in cols)
    out=np.zeros_like(v,dtype=object)
    for j in range(0,ncol,128):
        b=np.array(m[j:j+128],copy=True)
        assert b.min()>-level**2 and b.max()<level**2
        for i,row in enumerate(b,j):
            assert not row[i+1:].any()
            row[i+1:]=m[i+1:,i]
        for a,limb in enumerate([b%level,b//level]):
            for u,x in enumerate(cols):
                out[j:j+len(b)]+=(limb@x).astype(object)*level**(a+u)
    return out.T.tolist()
def check(space,source):
    data=rows()
    A=dot(data,columns(space,data))
    plan=plans()
    words=[A[n][j][0]for n in plan for j in (9,10)]
    if source is not None:
        xs=json.loads(source.read_bytes())
    else:
        xs=propose(space,words)
    assert len(xs)==len(words) and all(len(v)==ncol and all(type(y)==int and abs(y)<9*10**18 for y in v)for v in xs)
    ys=exact_mv(space,xs)
    floor=F(1,4096)-F(exact['row_max'],exact['denominator'])
    assert floor>F(1,8192)
    tab={}
    def add(z,U):return [sum(row)for row in zip(*(z[i]for i in U))]
    for i,(tag,(k,w,Y)) in enumerate(plan.items()):
        rows_={}
        for h1 in (9,10,19):
            U=[j for j in (9,10)if j==h1 or h1==19]
            V=[2*i+j-9 for j in U]
            res=Counter()
            for j in U:res.update(A[tag][j][1])
            l=-(res['low']);rh=res['high']
            x=add(xs,V);y=add(ys,V);z=add(words,V)
            dl=F(sum((c*X-g*P)**2 for c,g in zip(z,y)),(P*X*Q)**2)
            quad=F(sum(a*b for a,b in zip(x,y)),Q*X**2)
            assert quad>=0
            rem=sqrt(F(meta['entries']))*sqrt(l+rh)/Q+sqrt(F(meta['norm2']))*sqrt(F(len(data)))/(P*Q)
            radius=(sqrt(quad)+(sqrt(dl)+rem)/sqrt(floor))**2
            fee=sqrt(Y*(rh-l+radius))+sqrt(res['err'])*F(h['sigma'])
            rows_[str(h1)]=dict(low=res['below'],touch=res['touch'],miss=res['miss'],base_norm=up(sqrt(res['var'])),
                metric=up(Y),negative=up(-l),high=up(rh),inverse=up(radius),quadratic=up(quad),residual=up(sqrt(dl)),error=up(rem),
                input=up(sqrt(res['err'])*F(h['sigma'])),fee=up(fee))
        tab[tag]=rows_
    return tab,xs
if __name__=='__main__':
    files=here/'solution.json'
    tab,xs=check(Path(sys.argv[1]),None if '--solve' in sys.argv else files)
    for name,stuff in tab.items():print(name,[v['fee']for v in stuff.values()])
    if '--write' in sys.argv:
        for f,row in [(files,xs),(here/'signed.json',tab)]:
            with f.open('x',encoding='ascii')as stream:
                json.dump(row,stream,indent=1 if type(row)==dict else None);stream.write('\n')
    else:
        assert tab==read('density_outer/signed')
