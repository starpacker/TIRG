"""Fourth moments from the four force vertices with signs +,+,-,-."""
from packet import *
from fock import rbound
def ur(x):
    m=10**24
    a=isqrt(int(m*m*x))
    return F(a+(a*a<x*m*m),m)
def fmtval(x):
    m=10**18
    a=ceil(x*m)
    return f'{a//m}.{a%m:018d}'
def compile_at(path,check=False):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
    lib=Path(path)/('force.dll'if os.name=='nt'else'force.so')
    subprocess.run(cc+(['-DTEST']if check else [])+['-O3','-fPIC','-shared',str(here/'wick.c'),'-o',str(lib)],cwd=path,check=True)
    api=ct.CDLL(str(lib))
    p=ct.c_void_p
    api.force.argtypes=[p,p,p,ct.c_int,ct.c_int,ct.c_int,p,p]
    return api
def collect(api,tag,start=F(),end=F(1)):
    rows=bytes(package(tag,start,end))
    n=len(rows)//fmt.size
    assert n*32==len(rows)
    arr=np.zeros((8,4,81921),np.uint64)
    stats=np.zeros(17,np.uint64)
    m=t if tag=='F'else 122-t
    code=c.w[m]
    rc=api.force(struct.pack('<123i',*c.w),struct.pack('<123i',*c.q),rows,n,m,4 if tag=='F'else 32,arr.ctypes.data,stats.ctypes.data)
    assert rc==0,rc
    D={}
    for d in range(1,8):
        if not arr[d,0,40960]:continue
        bins=[]
        for l in range(d//2+1):
            a=arr[d,l]
            b={int(j)-40960:int(a[j]) for j in np.flatnonzero(a)}
            assert sum(b.values())==int(arr[d,0,40960])*comb(d,l)
            bins.append({k:F(x,fac(d)*B*comb(d,l))for k,x in b.items()})
        D[d]=bins+[{code-k:y for k,y in b.items()} for b in bins[:(d+1)//2][::-1]]
        assert len(D[d])==d+1
        if d%2==0:assert all(D[d][d//2].get(code-k)==y for k,y in D[d][d//2].items())
    return D,dict(channels=n,raw=stats[:8].tolist(),words=stats[8:16].tolist(),load=int(stats[-1]))
def graph(d):
    @cache
    def dot(a,b,h,r):
        x=d[a][r];y=d[b][r]
        return sum(v*y.get(h*k,0) for k,v in x.items())
    total=F()
    for l,w,x,y,u,v in product(range(max(d)+1),repeat=6):
        i,j,k,m=l+w+x,l+y+u,v+y+w,v+u+x
        if i not in d or j not in d or k not in d or m not in d:continue
        num=fac(i)*fac(j)*fac(k)*fac(m)
        den=fac(l)*fac(w)*fac(x)*fac(y)*fac(u)*fac(v)
        z=min(dot(i,j,-1,l)*dot(k,m,-1,v),dot(i,k,1,w)*dot(j,m,1,u),dot(i,m,1,x)*dot(j,k,1,y))
        total+=F(num,den)*ur(z)
    return total
def run(api,tag,start=F(),end=F(1)):
    d,stats=collect(api,tag,start,end)
    by={i:fac(i)*x[0][0] for i,x in d.items()}
    s=sum(by.values())
    v=graph(d)
    sigma=F(json.loads((here.parent/'density_mark_center'/'mass_checked.json').read_bytes())['sigma'])
    assert s*s*(1+sigma*sigma)<=v
    result=dict(stats=stats,by=[fmtval(by.get(j,0))for j in range(8)],
                gamma2=fmtval(s),gamma4=fmtval(v),mu=fmtval(ur(s+sigma*ur(v-s*s))))
    if tag=='F':
        l=rbound(d)
        assert v*v*(1+sigma*sigma)<=l
        result['gamma8']=fmtval(l)
        result['mu4']=fmtval(ur(ur(v+sigma*ur(l-v*v))))
    return result
def report(n=8):
    r=dict(n=n,rows=[],full={},table=[])
    with tempfile.TemporaryDirectory(prefix='tirg-phase-') as d:
        api=compile_at(d)
        try:
            for tag in ['F','G']:
                r['full'][tag]=run(api,tag)
                print(tag,json.dumps(r['full'][tag]),flush=True)
            for i in range(n):
                y={tag:run(api,tag,F(i,n),F(i+1,n))for tag in ('F','G')}
                r['table'].append(y)
                r['rows'].append(dict(F=y['F']['mu'],G=y['G']['mu'],F4=y['F']['mu4']))
                print(i,r['rows'][-1],flush=True)
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    return r
if __name__=='__main__':
    r=report(0 if '--quick'in sys.argv else 8)
    p=here/'checked.json'
    if '--store'in sys.argv:
        assert r['n']==8
        with p.open('x',encoding='ascii')as z:json.dump(r,z,indent=1);z.write('\n')
    elif p.exists():
        data=json.loads(p.read_bytes())
        if r['n']==0:assert r['full']==data['full']
        else:assert r==data
