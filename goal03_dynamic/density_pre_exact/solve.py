"""Pre-terminal amplitude certificate. No cached floating weights as inputs."""
from times import here,g,root,sha256,tables,catalog,scale,precision
import sys,json,ctypes as ct,subprocess,os,tempfile
from contextlib import contextmanager
from pathlib import Path
from itertools import permutations,product
from fractions import Fraction
from functools import cache

bits=86
def native_source():
    w=(g.work/'walk.c').read_text(encoding='ascii')
    return '\n'.join([w[:w.index('static int reverse_m(')],
            (here/'cells.c').read_text(encoding='ascii'),
            w[w.index('static int forward_m('):w.index('API int walk(')],
            (here/'api.c').read_text(encoding='ascii')])

@contextmanager
def compiler():
    with tempfile.TemporaryDirectory(prefix='tirg-pre-exact-')as tmp:
        program=Path(tmp)/'solve.c'
        program.write_text(native_source(),encoding='ascii')
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.environ.get('CC','cc')]
        lib=Path(tmp)/('solve.dll'if os.name=='nt'else 'solve.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(program),'-o',str(lib)],
                       cwd=tmp,check=True)
        api=ct.CDLL(str(lib))
        P,I=ct.c_void_p,ct.c_int
        api.setup.argtypes=[P]
        api.start_rows.argtypes=[P,I,P,I]
        api.gather.argtypes=[P,I,P,I,I,P,P,I]
        api.push.argtypes=[P,I,P,I]
        api.close_rows.argtypes=[P,I,P,I,P]
        try:
            assert sys.byteorder=='little' and ct.sizeof(ct.c_int)==4
            assert api.setup((ct.c_int*369)(*(i for x in g.X for i in x)))==0
            yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)

def group(E):
    idx={t:i for i,t in enumerate(g.X)}
    out=[]
    for perm in permutations(range(3)):
        for signs in product((-1,1),repeat=3):
            v=bytes(idx[tuple(x[i]*s for i,s in zip(perm,signs))]for x in g.X)
            if all(v[k]==k for k in E):out.append(v)
    assert 1<=len(out)<=8
    return b''.join(out),len(out)

denom=1500**2*g.L**5*g.U**3*scale
@cache
def scalar(k):
    a,b=g.scalar(k)
    assert abs(a)<=g.L**5*g.U**3 and b<=4
    assert (k>>26)%4+(k>>28)<=2
    return a<<bits

def run(api,E,patterns,dest=None):
    z=g.name(E)
    source=(root/(z+'.bin')).read_bytes()
    prev=json.loads((here.parent/'density_full_mark/gradient.json').read_bytes())['sources'][z]
    digest=sha256(source).hexdigest()
    assert digest==prev and len(source)%16==0
    n=len(source)//16
    rc=api.start_rows(source,n,*group(E))
    assert rc==0,rc
    table,rows,meta=tables(E,patterns)
    ops=[]
    for core,K in table.items():
        _,T,M,b=core
        stats=(ct.c_uint64*8)()
        tags=(ct.c_uint64*(1<<19))()
        nc=api.gather(T,len(T),M,len(M),b,stats,tags,len(tags))
        assert nc>0,nc
        seen=set()
        block=bytearray()
        for key in tags[:nc]:
            col=key%(1<<27)
            seen.add(col)
            a=scalar(key>>27)*K[col]
            x=(a+denom//2)//denom
            block.extend(x.to_bytes(16,'little',signed=True))
        assert seen==set(K),(len(seen),len(K))
        rc=api.push(T,len(T),bytes(block),nc)
        assert rc==0,rc
        ops.append(dict(latest=g.name(T),middle=g.name(M),mode=b,keys=len(K),
                        first=stats[1],paths=stats[2],products=nc))
    output=ct.create_string_buffer(32*n)
    summary=ct.create_string_buffer(896)
    rc=api.close_rows(source,n,output,bits,summary)
    assert not rc,rc
    names=['sum_radius','max_radius','sum_vs_old','max_vs_old','max_abs','squared_radius','squared_vs_old']
    audit={}
    for j,k in enumerate(names):
        a=summary.raw[j*128:(j+1)*128]
        audit[k]=[int.from_bytes(a[i:i+16],'little',signed=True)for i in range(0,128,16)]
    info=dict(previous=digest,sha256=sha256(output.raw).hexdigest(),rows=n,
              times=meta,kernels=ops,**audit)
    print(z,n,sum(v['paths']for v in ops),sum(v['products']for v in ops),
          max(audit['max_abs'])/2**bits,sum(audit['sum_radius'])/2**bits,
          sum(audit['sum_vs_old'])/2**bits,max(audit['max_vs_old'])/2**bits,
          sum(audit['squared_radius'])**.5/2**84,sum(audit['squared_vs_old'])**.5/2**84,flush=True)
    if dest is not None:
        dest=Path(dest)
        dest.mkdir(parents=True,exist_ok=True)
        path=dest/(z+'.bin')
        if path.exists():
            assert sha256(path.read_bytes()).hexdigest()==info['sha256']
        else:
            with path.open('xb')as f:f.write(output.raw)
    return info

def solve(selection,dest=None):
    results={}
    with compiler()as api:
        for E,patterns in catalog():
            z=g.name(E)
            if selection and z not in selection:continue
            results[z]=run(api,E,patterns,dest)
    return dict(bits=bits,time_bits=precision,squared_bits=168,groups=results)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('selection',nargs='*')
    parser.add_argument('--dest')
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=solve(args.selection,args.dest)
    path=here/'checked.json'
    if args.write:
        assert not args.selection
        with path.open('x',encoding='ascii')as f:
            json.dump(result,f,indent=1)
            f.write('\n')
    elif path.exists():
        old=json.loads(path.read_bytes())
        for k,v in result['groups'].items():assert v==old['groups'][k]
