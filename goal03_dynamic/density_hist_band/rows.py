"""Read the negative band block only. Derive the affine source there by a signed adjoint action."""
from pathlib import Path
import gzip,json,sys
from fractions import Fraction as F
from functools import cache
from math import factorial,prod,isqrt
from itertools import combinations
from collections import Counter
import numpy as np
here=Path(__file__).resolve().parent
def read(path):
    p=here.parent/(path+'.json')
    if p.is_file():return json.loads(p.read_bytes())
    return json.loads(gzip.decompress((here.parent/(path+'.json.gz')).read_bytes()))
def band(space):
    assert json.loads((space/'head.json').read_bytes())==read('density_high/checked')['source']
    part=[]
    for j in range(128):
        b=np.fromfile(space/f'p{j}',dtype=[('key','S16'),('col','<i8'),('v','<i8')])
        part.append(b[b['col']>0].copy())
    b=np.concatenate(part)
    assert len(b)==667745 and b['col'].max()==7959
    keys,idx=np.unique(b['key'],return_inverse=True)
    assert len(keys)==7959
    words=[bytes(sorted(bytes([61])*key[0]+bytes(i-1 for i in key[1:]if i)))for key in keys.tolist()]
    assert len(set(words))==7959 and max(map(len,words))==48
    return words,idx.ravel().astype(np.int32),b['col'].astype(np.int32)-1,b['v'].copy()
def compute(space):
    sys.path.insert(0,str(here.parent/'density_extra_freq'))
    from project import r,raw1,eta,b,T
    words,I,J,X=band(space)
    h,g,l,a,w=r.low()
    one=list(raw1())
    c=r.c
    V={u:v*F(prod(c.q[j]for j in u),500**len(u))for u,v in zip(h,one) if len(u)<=4}
    z={u:i for i,u in enumerate(h)}
    @cache
    def canon(H):return c.canon(H)
    def adj(H):
        n=len(H)
        y=F()
        for p in range(n-4,5):
            for ind in combinations(range(n),p):
                A=bytes(H[i]for i in ind)
                B=bytes(x for i,x in enumerate(H)if i not in ind)
                m=sum(c.w[i]for i in A)
                if not m:y+=V[canon(A)]*g[canon(B)]
                if n==6 and p==3 and m in c.ix:
                    i=c.ix[m]
                    y+=(1+V[canon(A+bytes([122-i]))]*F(500,c.q[i]))*g[canon(B+bytes([i]))]
        return y/T
    _,p,t,s=[F(j,10**12)for j in read('density_hist_radius/357')['point']]
    D=10**20
    def down(u,q):
        assert q>0
        j=isqrt((u*u*D*D/q)//1)
        return j if u>=0 else -j
    rows=[]
    hgram=Counter()
    for H in words:
        nu=F(c.rate(H),500)
        assert nu<144
        delta=144-nu
        n=len(H)
        if n<=5:
            i=z[H];weight=w[i]
            rh=l[i]
            v=(1+p+t)*rh+t*(2*(1-eta)*nu-2*b)*a[i]+s*one[i]
        elif n<=8:
            wt=F(500**n,prod(c.q[i]for i in H))
            weight=wt*c.mul(H)/c.orbit(H)
            rh=adj(H)*wt
            v=(1+p+t)*rh
        else:
            rows.append([H.hex(),int(delta*500),0,0])
            continue
        hgram[n,(c.rate(H)-1487*n)//4500]+=rh*rh/weight
        rows.append([H.hex(),int(delta*500),down(v,delta*weight),down(rh,delta*weight)])
    check=read('density_adjoint4/fixed')
    for n in [6,7,8]:
        for j,lo,hi in check['hist'][str(n)]:
            if 1487*n+4500*j<72000:
                assert lo<=hgram[n,j]*T*T<=hi
    # Check the entire negative-only source vector against earlier interval data.
    f=read('density_hist_radius/357_forms')
    totals=[0]*7959;err=[0]*7959
    for i,j,x in zip(I.tolist(),J.tolist(),X.tolist()):
        val=-rows[i][3]
        totals[j]+=val*x;err[j]+=abs(val)+1+abs(x)
    for t,e,y,r0 in zip(totals,err,f['rhs'][2],f['width'][2]):
        assert abs(t-(D//T)*y)<=e+(D//T)*r0
    return rows
if __name__=='__main__':
    table=compute(Path(sys.argv[1]))
    print(len(table),table[0],flush=True)
    p=here/'rows.json.gz'
    if p.exists():assert json.loads(gzip.decompress(p.read_bytes()))==table
    elif '--save'in sys.argv:
        with p.open('xb')as f:f.write(gzip.compress(json.dumps(table,separators=(',',':')).encode(),mtime=0))
