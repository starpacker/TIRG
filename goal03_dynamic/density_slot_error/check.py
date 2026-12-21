"""Independent integer slot reconstruction. Binary64 data are decoded as dyadics."""
from pathlib import Path
import tempfile,os,sys,json,subprocess,ctypes as ct,hashlib,struct
from fractions import Fraction as F
from math import factorial as fac,comb
from contextlib import contextmanager
from itertools import permutations,product
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'density_pre_exact'))
from times import g,enc
from transfer import up,force,bounded

def note(z):
    return json.loads((here.parent/(z+'.json')).read_bytes())

def extra():
    script="""import sys,json
sys.path.insert(0,sys.argv[1])
from source import selection
print(json.dumps([[h.hex(),str(x),str(y)]for h,(x,y)in selection()[0].items() if len(h)>=6]))"""
    v=json.loads(subprocess.check_output([sys.executable,'-B','-X','utf8','-c',script,str(here.parent/'density_overlap')]))
    out={n:bytearray()for n in (6,7,8)}
    for k,a,b in v:
        w=bytes.fromhex(k)
        a,b=F(a),F(b)
        assert a*b>0 and 0<=b-a<=F('1e-30')
        rate=sum(g.q[g.K[i]]for i in w)
        scale=F(500*10**6*2**70,rate)
        x=(a+b)*scale//2
        assert x-2<=a*scale<=b*scale<=x+2
        out[len(w)].extend(w.ljust(8,b'\xff')+x.to_bytes(16,'little',signed=True))
    assert [len(d)//24 for d in out.values()]==[5,1,70]
    return {n:bytes(d)for n,d in out.items()}

def axis():
    idx={k:i for i,k in enumerate(g.X)}
    group=[bytes(idx[tuple(k[i]*s for i,s in zip(p,z))]for k in g.X)
           for p in permutations(range(3))for z in product((-1,1),repeat=3)]
    assert len(set(group))==48
    return b''.join(group)

def sha(data):
    return hashlib.sha256(data).hexdigest()
def digest(path):
    h=hashlib.sha256()
    with path.open('rb')as f:
        while b:=f.read(1<<20):h.update(b)
    return h.hexdigest()

@contextmanager
def native():
    with tempfile.TemporaryDirectory(prefix='tirg-slot-')as temp:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc'] if zig.is_file()else [os.environ.get('CC','cc')]
        lib=Path(temp)/('slot.dll'if os.name=='nt'else'slot.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'slot.c'),'-o',str(lib)],cwd=temp,check=True)
        api=ct.CDLL(str(lib))
        P,I=ct.c_void_p,ct.c_int
        api.start.argtypes=[P,P,P,P]
        api.put_source.argtypes=[P,I,I,I]
        api.feed.argtypes=[P,I,P,I]
        api.finish.argtypes=[P,P,P]
        assert sys.byteorder=='little' and ct.sizeof(I)==4
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)

def last(v,s):
    assert len(v)==8
    result=[F(0)]*11
    for m,w in enumerate(v):
        for j,c in enumerate(s):
            for l in range(min(m,j)+1):
                k=m+j-2*l
                size=comb(m,l)*comb(j,l)*fac(l)
                result[k]+=w*size*up(c*F(fac(k),fac(m)*fac(j)))
    return dict(vector_by_degree=bounded(v),scalar_by_degree=bounded(result),
                vector=bounded([up(sum(x*x for x in v))])[0],
                scalar=bounded([up(sum(x*x for x in result))])[0],
                centered_scalar=bounded([up(sum(x*x for x in result[1:]))])[0])

def check(work,pre):
    expected=note('density_full_mark/gradient')
    cache=note('density_pre_exact/checked')
    static=note('density_middle/sources')
    extras=extra()
    assert cache['bits']==86
    path=work/'gradient'
    assert digest(path)==expected['sha256'] and path.stat().st_size==88*sum(expected['orders'])
    fname=os.fsencode(path)
    assert sum(row['count']for row in static)==2053254
    shards={}
    with native()as api:
        momentum=(ct.c_int*123)(*(x+64*y+4096*z for x,y,z in g.X))
        rc=api.start(fname,axis(),(ct.c_int*123)(*(g.q[j]for j in g.K)),momentum)
        assert rc==0,rc
        for meta in static:
            n=meta['n']
            raw=(work/f'source{n}').read_bytes()
            assert sha(raw)==meta['sha256'] and len(raw)==24*meta['count']
            for j,payload in enumerate((raw,extras[n])):
                rc=api.put_source(payload,n,len(payload)//24,j)
                assert rc==0,rc
            del raw
        print('Verified all static words and 76 supplements.',flush=True)
        for name,meta in cache['groups'].items():
            raw=(pre/(name+'.bin')).read_bytes()
            assert sha(raw)==meta['sha256'] and len(raw)==32*meta['rows']
            assert expected['sources'][name]==meta['previous']
            rc=api.feed(raw,meta['rows'],enc(name),len(name))
            assert rc==0,(name,rc)
            shards[name]=meta['sha256']
            print(name,meta['rows'],flush=True)
            del raw
        buf=ct.create_string_buffer(2*6*9*16)
        counts=(ct.c_uint64*(7*9))()
        rc=api.finish(fname,buf,counts)
        assert rc==0,rc
    cs=[list(counts[9*i:9*i+9])for i in range(7)]
    assert cs[0]==cs[4]==expected['orders']
    assert cs[1][6:]==[79284,133944,1840026] and cs[2][6:]==[5,1,70]
    assert cs[5]==[i*x for i,x in enumerate(cs[0])]
    target=500*2**158
    checks={}
    s=force()
    assert list(map(str,s))==note('density_pre_exact/transfer')['force_squared']
    for i,kind in enumerate(['dynamic','static','combine_roundoff','exact_sum','rounded_sum','new_center']):
        def read(j):
            p=buf.raw[j*9*16:(j+1)*9*16]
            y=[int.from_bytes(a,'little',signed=True)for a, in struct.iter_unpack('16s',p)]
            assert y[0]==0 and min(y)>=0
            return y[1:]
        squared=read(i)
        result=last([up(F(x,target)) for x in squared],s)
        print(kind,result['vector'],result['scalar'])
        checks[kind]=dict(squared=squared,max_error_units=read(i+6),**result)
    return dict(gradient=expected['sha256'],pre=shards,static=[z['sha256']for z in static],
                extra={str(n):sha(t)for n,t in extras.items()},squared_scale=target,bits=70,
                counts=cs,bounds=checks)
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    base=Path(tempfile.gettempdir())
    parser.add_argument('--work',type=Path,default=base/'tirg-m6-056mn_um')
    parser.add_argument('--pre',type=Path,default=base/'tirg-pre-exact')
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    result=check(args.work,args.pre)
    dest=here/'checked.json'
    if args.write:
        with dest.open('x',encoding='ascii')as f:
            json.dump(result,f,indent=1);f.write('\n')
    elif dest.exists():assert result==json.loads(dest.read_bytes())
