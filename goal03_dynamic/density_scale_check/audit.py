"""Independent form audit using the orbit generator, without the producer's low() or terms.py."""
from fractions import Fraction as F
from itertools import product,permutations
from collections import Counter
from pathlib import Path
from math import lcm,prod,factorial,isqrt
from functools import cache
import json,gzip,sys,struct,hashlib
here=Path(__file__).resolve().parent
proj=here.parent
scale=proj/'density_hist_scale'
def rd(path):
    p=proj/path
    return json.loads(gzip.decompress(p.read_bytes())if p.suffix=='.gz' else p.read_bytes())
k=F(357,1000);c=F(301,1000);b=F('43.27802432937124');eta=F('.632310375')
ell=1-eta-k;alpha=ell/k
assert b/144<c<=k<1-eta
size=7959;P=2**40
points=[v for v in product(range(-3,4),repeat=3)if sum(i*i for i in v)<=9]
rate=[1487+4500*sum(i*i for i in v)for v in points]
perm=[bytes.maketrans(bytes(range(123)),bytes(points.index(tuple(x[j]*u[p[j]]for j in range(3)))for u in points))
      for p in permutations(range(3))for x in product((1,-1),repeat=3)]
@cache
def omega(h):
    n=len(set(bytes(sorted(h.translate(m)))for m in perm))
    return F(prod(factorial(z)for z in Counter(h).values())*500**len(h),n*prod(rate[i]for i in h))
def nu(h):return F(sum(rate[i]for i in h),500)
def enc(h):return (bytes([h.count(61)])+bytes(i+1 for i in h if i!=61)).ljust(16,bytes(1))
def floors(t):return F((t*10**24)//1,10**24)
def ceil24(t):return -floors(-t)
def polar():
    # Form μg(L φ_i) and γ(L φ_i) on each relevant column of an orbit-average Wick basis.
    z=gzip.decompress((proj/'density_patch/operator.gz').read_bytes())
    n=int.from_bytes(z[:8],'little')
    den,names,table=json.loads(z[8:8+n])
    h=list(map(bytes.fromhex,names))
    offset=8+n
    ptr=memoryview(z)[offset:offset+4*len(h)].cast('I')
    offset+=4*len(h)
    row=memoryview(z)[offset:offset+2*ptr[-1]].cast('H')
    ids=memoryview(z)[offset+2*ptr[-1]:].cast('I')
    assert len(ids)==len(row) and h[0]==b''
    g=rd('density_adjoint4/g.json')
    Z=lcm(*rate)**4*10**12
    w=[]
    for i,(hk,m,x)in enumerate(g):
        H=h[i];assert H==bytes.fromhex(hk)
        v=round(x*10**12)*500**len(H)*Z//(10**12*prod(rate[j]for j in H))
        w.append(v)
    assert w[0]==Z and len(g)==848
    pol=Counter()
    tag={}
    for i,H in enumerate(h):
        r=nu(H)
        if r>=144 and i>=len(w):continue
        weight=omega(H)
        yg=F(w[i],Z)if i<len(w)else F()
        if i:
            a=sum(w[row[j]]*table[ids[j]]for j in range(ptr[i-1],ptr[i])if row[j]<len(w))
            d=sum(table[ids[j]]for j in range(ptr[i-1],ptr[i])if not row[j])
            R=F(a,den*Z);U=F(d,den)
            if r<144:pol['J']+=R*R/(weight*r)
        else:R=U=F()
        if not yg:continue
        pol['G']+=yg*yg/weight
        pol['E']+=r*yg*yg/weight
        pol['R']+=R*yg/weight
        pol['U']+=U*yg/weight
        s=(abs(r-144)if H else F(72,25))*yg**2/weight
        tag[enc(H)]=isqrt((s*10**36)//1)*(-1 if yg<0 else 1)
    assert tag[bytes(16)]==isqrt(72*10**36//25)
    for n,rows in rd('density_adjoint4/fixed.json')['hist'].items():
        for m,lo,hi in rows:
            nu0=F(1487*int(n),500)+9*m
            if nu0<144:pol['J']+=F(lo,10**24)/nu0
    a,j,t,s=map(lambda x:F(x,10**12),rd('density_hist_radius/357.json')['point'])
    q=b*(s*s+2*t*s+t*t*pol['G'])-(1-eta)*t*t*pol['E']-t*s*pol['U']-t*(t+1)*pol['R']
    return tag,floors(q),floors(q+j*j*pol['J']/(4*ell)),pol
def check(terms,space):
    tag,Q,C,pol=polar()
    assert F(terms['polar'])==Q and F(terms['C'])==C
    g=[0]*size;r=g.copy();cnt=0;constant=0
    for i in range(128):
        with (space/f'p{i}').open('rb')as f:
            while (buf:=f.read(2**20)):
                for key,j,x in struct.iter_unpack('<16sqq',buf):
                    y=tag.get(key)
                    if y is None:continue
                    n=abs(j)-1
                    assert 0<=n<size
                    if key==bytes(16):
                        assert j<0
                        constant+=1
                    g[n]+=x*y
                    r[n]+=(1+abs(x))*(1+abs(y))-abs(x*y)
                    cnt+=1
    assert g==terms['tg'] and r==terms['error'] and cnt==terms['touch'] and constant>0
    return dict(Q=str(Q),C=str(C),touched=cnt,constant=constant,source={i:str(floors(v))for i,v in pol.items()})
if __name__=='__main__':
    w,z=map(Path,sys.argv[1:3])
    t=rd(w/'polar.json.gz')
    info=check(t,z)
    print(info)
    f=here/'polar.json'
    if f.exists():assert info==json.loads(f.read_bytes())
    else:
        with f.open('x')as fp:json.dump(info,fp,indent=1);fp.write('\n')
