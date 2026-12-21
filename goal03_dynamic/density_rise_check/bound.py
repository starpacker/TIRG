"""Rational crossing estimates via mark-oriented integer histograms. No expanded high words."""
from cross import *
from independent import up,root
from nine import all7
from functools import cache
from math import ceil
scale=10**13
fine=10**15
tilt=np.array([2,2,2,2,3,3,2,2,2,2],np.int32)[classid]
def init2(tmp):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc'] if zig.exists()else[os.getenv('CC','cc')]
    lib=tmp/('sum.dll'if os.name=='nt'else'sum.so')
    subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'sum.c'),'-o',str(lib)],cwd=tmp,check=True)
    a=ct.CDLL(str(lib))
    a.push.argtypes=[ct.c_int,ct.c_int]+[ct.c_void_p]*10
    return a
def chunks(work,n):
    original=work/f'source{n}'
    sha=hashlib.sha256()
    if n==8:
        with original.open('rb')as f:
            while block:=f.read(16384*24):
                sha.update(block)
                H=np.frombuffer(block,np.uint8).reshape(-1,24)[:,:8].copy()
                A=[abs(val(x))+2 for x, in struct.iter_unpack('<8x16s',block)]
                yield H,A
    else:
        raw=original.read_bytes()
        sha.update(raw)
        source={h:val(x)for h,x in struct.iter_unpack('<7sx16s',raw)}
        D=hashlib.sha256();T=hashlib.sha256()
        with (work/'out7').open('rb')as f,(work/'ans7_7').open('rb')as a:
            while block:=f.read(16384*40):
                data=a.read(len(block));D.update(block);T.update(data)
                H=np.frombuffer(block,np.uint8).reshape(-1,40)[:,:7].copy()
                rates=(4500*K[H]+1487).sum(axis=1).tolist()
                A=[]
                for i,rate in enumerate(rates):
                    h=block[40*i:40*i+7]
                    y=source.pop(h,0)+500*val(data[i*40:i*40+16])//rate
                    A.append(abs(y)+3)
                yield H,A
            assert not a.read(1)
        assert not source and D.hexdigest()==read('density_seven/checked')['sha256']
        assert T.hexdigest()==read('density_pair7/checked')['sha256']
    assert sha.hexdigest()==read('density_middle/sources')[n-6]['sha256']
def collect2(lib,work,n):
    B=np.zeros((10,73,2,2197),np.uint64)
    D=np.zeros((10,73,2),np.uint64)
    p=[classid.astype(np.int32),K.astype(np.int32),tilt,rot,idv,lut,B,D]
    data={};count=0
    for H,A in chunks(work,n):
        count+=len(H)
        w=norms(H).tolist()
        U=np.sum(1<<(4*classid[H]),axis=1).tolist()
        for x in set(U)-data.keys():
            r=[qr[j]for j in flatten(decode(x))]
            assert len(r)==n
            data[x]=48*10**36*prod(r)
        base=scale*500**n
        y=np.array([-(-x*x*k*base//data[u])for x,k,u in zip(A,w,U)],np.uint64)
        args=[H,y]+p
        assert all(x.flags['C_CONTIGUOUS']for x in args)
        rc=lib.push(n,len(H),*(a.ctypes.data for a in args))
        assert rc==0,rc
    print('projection',n,count,len(data),flush=True)
    return B,D
@cache
def sums(a,r):
    # Integer ceiling of each positive ordered contribution, before evaluating
    # the destination rate. Return the 1, t_i and t_v t_w contractions.
    M=np.zeros((4,9*r+1,123),np.int64)
    x=classes[a]
    for v in product(modes,repeat=r-1):
        p=plus(x,*(opp(t)for t in v))
        if p not in num:continue
        z=v+(p,)
        k=sum(int(K[num[t]])for t in z)
        i=num[v[0]]
        b=-F(1,6)if r==3 else -F(103,250)-F(9,50)*sum(b*c for b,c in zip(*z))
        j=ceil(fine*b*b/prod(Q[t]for t in z))
        f=int(tilt[i]);h=prod(int(tilt[num[t]])for t in z[1:])
        M[:,k,i]+=[j,j*f,j*h,j*h*f]
    # 123^2 terms at most, but <=123 per (k,i). All entries are nonnegative.
    assert np.min(M)>=0
    return M
def charge(B,D,n,r):
    m=n+r-1;X=Counter()
    post=np.where(lut<0,0,tilt[lut])
    for a,x in enumerate(classes):
        g=sums(a,r)
        k=code(x)
        assert np.count_nonzero(partial==k)==1
        # index 0 for the diagonal. 1 and 2 for the one- and two-leg
        # exchange classes. In the fully disjoint class, the new active
        # sum is the momentum of the chosen old subset.
        I=post[16384+np.add.outer(k-idv,partial)].astype(np.int64)
        T1=g[1]@I
        if r==3:T2=g[2]@post[16384+np.add.outer(idv,partial)].astype(np.int64)
        for j in range(9*r+1):
            for L in range(9*(n-1)+1):
                den=m*1487+4500*(L+j)
                factor=F(factorial(r)*qr[a],scale*fine*den)
                v=int(D[a,L,0])*int(g[0,j].sum())
                if v:X[0]+=v*factor
                if B[a,L,0].any():
                    v=sum(int(B[a,L,0,t])*int(T1[j,t])for t in np.flatnonzero(B[a,L,0]))
                    X[1]+=v*r*factor/36
                if r==3:
                    if B[a,L,1].any():
                        v=sum(int(B[a,L,1,t])*int(T2[j,t])for t in np.flatnonzero(B[a,L,1]))
                        X[2]+=v*3*factor/216
                    y=int(D[a,L,1])
                else:
                    y=sum(int(B[a,L,1,t])*int(post[16384+partial[t]])for t in np.flatnonzero(B[a,L,1]))
                X[r]+=y*int(g[3,j].sum())*factor/6**(r+1)
    return dict(negative=up(root(sum(X.values()))),unsym=up(root(X[0]*comb(m,r))),
        squares=[up(X[j])for j in range(r+1)])
def calculate(work):
    totals={}
    with tempfile.TemporaryDirectory(prefix='tirg-risemass-')as d:
        lib=init2(Path(d))
        try:
            for n in [8,7]:
                B,D=collect2(lib,work,n)
                for r in ([2,3]if n==8 else [3]):
                    totals[f'{n}_{n+r-1}']=charge(B,D,n,r)
                    print(n,r,totals[f'{n}_{n+r-1}'],flush=True)
                del B,D
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(lib._handle)
    return totals
if __name__=='__main__':dump(calculate(Path(sys.argv[1])),'bound.json')
