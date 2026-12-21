"""Complete list of canonical balanced octets and six-slot pair contexts."""
from pathlib import Path
import sys
folder8=Path(__file__).resolve().parent
sys.path.insert(0,str(folder8.parent/'density_second'))
from refine import *
def digest(path):
    h=hashlib.sha256()
    with path.open('rb')as f:
        while b:=f.read(1<<22):h.update(b)
    return h.hexdigest()
def library(work,name):
    zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
    lib=work/(name+('.dll'if os.name=='nt'else '.so'))
    subprocess.run(cc+['-O3','-fPIC','-shared',str(folder8/(name+'.c')),'-o',str(lib)],cwd=work,check=True)
    api=ct.CDLL(str(lib))
    ip=lambda v:struct.pack('<123i',*v)
    api.init.argtypes=[ct.c_void_p]*3
    assert sys.byteorder=='little' and len(c.trans)==48
    assert api.init(ip(c.w),ip(c.q),b''.join(t[:123]for t in c.trans))==0
    return api
def close(api):
    if os.name=='nt':
        import _ctypes
        _ctypes.FreeLibrary(api._handle)
def output(work,fn):
    p=work/fn
    assert not p.exists()
    return os.fsencode(p)
def run(work):
    api=library(work,'basis')
    api.build.argtypes=[ct.c_char_p,ct.c_char_p,ct.c_void_p]
    z=(ct.c_uint64*12)()
    try:
        rc=api.build(output(work,'b6'),output(work,'b8'),z)
        assert not rc,(rc,list(z))
    finally:close(api)
    assert z[8]==31142228
    for n in (6,8):assert (work/f'b{n}').stat().st_size==z[n]*(8 if n==6 else 16)
    return dict(prefix=list(z)[:6],contexts=z[6],octets=z[8],incidences=z[9],
                oriented_edges=z[10],oriented_words=z[11],b6=digest(work/'b6'),b8=digest(work/'b8'))
if __name__=='__main__':print(json.dumps(run(Path(sys.argv[1])),indent=1))
