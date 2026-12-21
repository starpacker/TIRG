"""Group-averaged forward lift at selected actual octets, reconstructed on Cartesian modes."""
from independent import *

def bytes16(x):return int.from_bytes(x,'little',signed=True)
N=31142228
def shape(w):
    p=w/'b8'
    assert p.stat().st_size==16*N
    B=config('density_oct/basis')
    digest8=hashlib.sha256()
    last=-1;total8=0
    V0=np.array(V,dtype=np.int16)
    Q=np.array(q,dtype=np.int64)
    with p.open('rb')as f:
        while raw:=f.read(16*125000):
            digest8.update(raw)
            R=np.frombuffer(raw,dtype='u1').reshape(-1,16)
            J=np.frombuffer(raw,dtype='>u8')[::2]
            assert int(J[0])>last and np.all(J[1:]>J[:-1])
            last=int(J[-1])
            P=R[:,:8]
            assert np.all(P[:,1:]>=P[:,:-1]) and np.all(P<123)
            assert not np.any(V0[P].sum(axis=1))
            assert np.array_equal(np.frombuffer(raw,dtype='<u4')[2::4],Q[P].sum(axis=1))
            mult=np.ones(len(P),dtype=np.int32)
            times=np.ones(len(P),dtype=np.int32)
            for j in range(1,8):
                times=1+(P[:,j]==P[:,j-1])*times
                mult*=times
            assert np.array_equal(np.frombuffer(raw,dtype='<u2')[6::8],mult)
            assert np.all(R[:,14]>0) and np.all(48%R[:,14]==0) and not np.any(R[:,15])
            total8+=int(R[:,14].sum())
    assert digest8.hexdigest()==B['b8'] and total8==B['oriented_words']
    return total8
def extreme(w):
    p=w/'lift6'
    T=config('density_oct/six')
    assert p.stat().st_size==24*N
    dh=hashlib.sha256()
    index=0
    mn=(0,None);mx=(0,None);radius=(0,None);nz=0
    with p.open('rb')as f:
        while raw:=f.read(24*125000):
            dh.update(raw)
            V=np.frombuffer(raw,dtype=[('low','<u8'),('high','<i8'),('e','<u8')])
            nz+=int(np.count_nonzero(V['low']|V['high'].view('u8')))
            imax=np.flatnonzero(V['high']==V['high'].max())
            imin=np.flatnonzero(V['high']==V['high'].min())
            a=int(imax[V['low'][imax].argmax()])
            b=int(imin[V['low'][imin].argmin()])
            c=int(V['e'].argmax())
            z=lambda i:bytes16(raw[24*i:24*i+16])
            if z(a)>mx[0]:mx=(z(a),index+a)
            if z(b)<mn[0]:mn=(z(b),index+b)
            if int(V['e'][c])>radius[0]:radius=int(V['e'][c]),index+c
            index+=len(V)
    assert index==N and dh.hexdigest()==T['sha256'] and radius[0]==T['radius'] and nz==T['nonzero_centers']
    return dict(min_center=mn[1],max_center=mx[1],max_radius=radius[1])
def row(f,i):
    f.seek(16*i)
    h,r,m,b,d=struct.unpack('<8siHBB',f.read(16))
    assert d==0 and min(orbit(h))==h and b==len(orbit(h)) and r==rate(h) and m==multi(h)
    return h
def locate(f,H):
    h=min(orbit(H))
    a,b=0,N
    while a<b:
        j=(a+b)//2
        f.seek(16*j)
        if f.read(8)<h:a=j+1
        else:b=j
    assert a<N and row(f,a)==h
    return a
def directed(H):
    # First find the possible input orbits, with no use of multiplicities.
    pre=set()
    for A in combinations(H,3):
        p=total(A)
        if p not in num:continue
        K=H
        for t in A:K=K.replace(bytes([t]),b'',1)
        pre.add(min(orbit(K+bytes([num[p]]))))
    # Forward application at one fixed representative of each SOURCE orbit.
    # Project all output orientations of H, with all six derivative positions.
    count=Counter()
    for J in pre:
        for m in range(6):
            kept=J[:m]+J[m+1:]
            for y in orbit(H):
                for i in kept:
                    if i not in y:break
                    y=y.replace(bytes([i]),b'',1)
                else:
                    assert len(y)==3 and total(y)==V[J[m]]
                    count[J]+=len(set(permutations(y)))
    assert pre==set(count)
    return count
def sources(w,need):
    raw=(w/'source6').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==config('density_middle/sources')[0]['sha256']
    fmt=struct.Struct('<6s2x16s')
    coeff={H:bytes16(z) for H,z in fmt.iter_unpack(raw)}
    assert len(coeff)*24==len(raw)
    exact={H:[F(),F()] for H in need}
    for old,h,l,r in json.loads(gzip.decompress((root/'density_six/words6.json.gz').read_bytes())):
        H=bytes.fromhex(h)
        if old or H not in need:continue
        a,b=[F(x)*500*10**24/rate(H)for x in (l,r)]
        assert coeff[H]<=a<=b<=coeff[H]+2
        exact[H]=[a,b]
    for stage in ('density_self','density_second'):
        seen=set()
        for H,X in fmt.iter_unpack(gzip.decompress((root/stage/'trial.gz').read_bytes())):
            assert H not in seen
            seen.add(H)
            z=bytes16(X)*500
            coeff[H]=coeff.get(H,0)+z//rate(H)
            if H in need:exact[H]=[v+F(z,rate(H))for v in exact[H]]
    assert len(coeff)==165966 and max(map(abs,coeff.values()))<2**89
    assert hashlib.sha256(b''.join(fmt.pack(H,z.to_bytes(16,'little',signed=True))
                                  for H,z in sorted(coeff.items()))).hexdigest()==config('density_oct/six')['source']
    for H,(l,r)in exact.items():assert coeff[H]<=l<=r<=coeff[H]+4
    return coeff,exact
def run(w):
    n=shape(w)
    ext=extreme(w)
    indices={0,1,N-1,N-2,N//3,N//2,2*N//3,*ext.values()}
    with (w/'b8').open('rb')as f:
        for v in ([0,122]*4,[50,72]*3+[61,61],[61]*8,[0,122]+[61]*6,
                  [1,121,15,107,32,90,13,109],[0,122,16,106,19,103,61,61]):
            indices.add(locate(f,bytes(v)))
        targets={i:row(f,i)for i in sorted(indices)}
    weights={i:directed(H)for i,H in targets.items()}
    need={H for c in weights.values()for H in c}
    val,exact=sources(w,need)
    results={}
    with (w/'lift6').open('rb')as f:
        for i,A in weights.items():
            f.seek(24*i)
            x,e=struct.unpack('<16sQ',f.read(24))
            z=bytes16(x)
            expected=-F(sum(v*val[H]for H,v in A.items()),6)
            radius=1+ceil(F(4*sum(A.values()),6))
            assert z==int(expected) and e==radius
            l,r=[-sum(v*exact[H][j]for H,v in A.items())/6 for j in (1,0)]
            assert z-e<=l<=r<=z+e
            results[str(i)]=dict(octet=targets[i].hex(),inputs=len(A),ordered=sum(A.values()),mid=z,error=e,
                           truth_nano=[(l-z)*10**9//1,ceil((r-z)*10**9)])
    return dict(rows=N,raw=n,source_keys=len(need),extreme=ext,verified=results)
if __name__=='__main__':receipt('lift',run(Path(sys.argv[1])))
