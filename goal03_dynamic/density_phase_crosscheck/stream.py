"""Read-only full-band verification in native signed 128-bit integer arithmetic."""
import os,sys,ctypes as ct,json,gzip,subprocess,tempfile
from pathlib import Path
from contextlib import contextmanager
from hashlib import sha256
from fractions import Fraction as F
from math import isqrt,ceil
from itertools import product
import numpy as np
here=Path(__file__).resolve().parent
def get(name):
    p=here.parent/(name+'.json')
    return json.loads(p.read_bytes())
def phase(name):return get('density_phase_current/'+name)
def compressed():return json.loads(gzip.decompress((here.parent/'density_phase_current'/'grids.json.gz').read_bytes()))
N=7959
Q=1<<40;G=1<<46;X=10**18
b=F('43.27802432937124')
k=b/144;ell=1-F('.632310375')-k
def diag(n,j):
    t=F('2.974')*n+9*j
    d=t-144
    return t,d,(d if d<0 else d+t*ell/k)
def root_factor(n,j):
    t,d,y=diag(n,j)
    x=t*abs(d)*(1<<96)/y**2
    a=isqrt(int(x))
    assert a*a<=x<(a+1)**2 and a<(1<<53)
    return a if d>0 else -a
def ints(buf):
    p=buf.raw
    return [int.from_bytes(p[j:j+16],'little',signed=True)for j in range(0,len(p),16)]
P=ct.c_void_p
@contextmanager
def library():
    with tempfile.TemporaryDirectory(prefix='tirg-inner-')as td:
        d=Path(td);f=d/('read.dll'if os.name=='nt'else'read.so')
        zig=d.parent/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
        subprocess.run(cc+['-O3','-shared','-fPIC',str(here/'read.c'),'-o',str(f)],check=True,cwd=d)
        api=ct.CDLL(str(f))
        api.accept.argtypes=[ct.c_int,P]
        api.readrows.argtypes=[ct.c_int]*2+[P]*3
        api.finish.argtypes=[P]
        api.matrix.argtypes=[ct.c_int]*2+[P]*3
        try:yield api
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
def check_rows(api,space,work,z):
    band=get('density_high/checked')['source']
    assert json.loads((space/'head.json').read_bytes())==band
    assert api.setup()==0
    size=0
    try:
        for j in range(128):
            data=(space/f'p{j}').read_bytes()
            size+=len(data)//32
            assert not len(data)%32 and size<=band['entries']
            rc=api.accept(len(data)//32,data)
            assert rc==0,rc
        assert size==band['entries']
        print('band entries',size,flush=True)
        rate=np.array([sum(i*i for i in x)for x in product(range(-3,4),repeat=3)if sum(i*i for i in x)<=9],'i4')
        for n in [7,8]:
            tab=z['stats'][str(n)]
            scale=np.array([root_factor(n,j)for j in range(9*n+1)],'<i8')
            sha=sha256()
            f=work/f'rows{n}.bin'
            assert f.stat().st_size==72*phase(f'rank{n}')['counts'][0]
            with f.open('rb')as stream:
                for raw in iter(lambda:stream.read(72*65536),b''):
                    sha.update(raw)
                    rc=api.readrows(len(raw)//72,n,raw,rate.ctypes.data,scale.ctypes.data)
                    assert not len(raw)%72 and not rc,rc
            assert sha.hexdigest()==tab['sha256']
            print('rank',n,'stream verified',flush=True)
        out=ct.create_string_buffer(16*(N+6+4*(64+73)))
        assert api.finish(out)==0
    finally:api.release()
    v=iter(ints(out))
    assert next(v)==band['entries']and next(v)==band['norm2']
    for n in (7,8):
        t=z['stats'][str(n)]
        assert next(v)==phase(f'rank{n}')['counts'][1]and next(v)==t['size']
        assert [[next(v)for _ in range(4)]for j in range(9*n+1)]==t['hist']
    assert list(v)==z['rhs']
    return size
def check_matrix(api,space,z):
    rows=get('density_extra_freq/vectors')['inverse']+[z['inverse']]
    assert len(rows)==6 and all(len(a)==N and all(type(x)==int and abs(x)<9*X for x in a)for a in rows)
    vals=np.ascontiguousarray(np.array(rows,dtype='<i8').T)
    out=ct.create_string_buffer(N*6*16)
    sha=sha256()
    with (space/'mat').open('rb')as f:
        n=0
        for data in iter(lambda:f.read(128*N*8),b''):
            sha.update(data)
            D=len(data)//(8*N)
            assert len(data)==8*N*D
            rc=api.matrix(n,D,data,vals.ctypes.data,out)
            assert rc==0,rc
            n+=D
    assert n==N and sha.hexdigest()==get('density_high/exact')['matrix_sha256']
    vals=ints(out)
    Y=[vals[i::6]for i in range(6)]
    assert Y[5]==z['product']
    table=get('density_fenchel/correction')
    B=[[sum(u*v for u,v in zip(x,y))for x in rows]for y in Y]
    assert B==list(map(list,zip(*B)))
    assert table['grid']==Q*X*X and [v[:5]for v in B[:5]]==[v[:5]for v in table['matrix'][:5]]
    return B,Y
if __name__=='__main__':
    z=compressed()
    with library()as api:
        check_rows(api,Path(sys.argv[1]),Path(sys.argv[2]),z)
        B,Y=check_matrix(api,Path(sys.argv[1]),z)
    print('all signed quantities verified')
