"""Verify every proposal recurrence and final candidate pairing with the basis."""
from norm import *
def check(w,n):
    result={}
    with tempfile.TemporaryDirectory(prefix='tirg8step-')as tmp:
        z=Path(tmp)
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.environ.get('CC','cc')]
        lib=z/('step.dll'if os.name=='nt'else'step.so')
        subprocess.run(cc+['-O3','-fPIC','-shared',str(here/'step.c'),'-o',str(lib)],cwd=z,check=True)
        api=ct.CDLL(str(lib))
        try:
            api.verify.argtypes=[ct.c_char_p]*5
            path=lambda k:os.fsencode(w/k)
            for step in range(1,n+1):
                previous=None if step==1 else path(f'x8_{step-1}')
                rhs=path('rhs8'if step==1 else f'r8_{step-1}')
                trial=path(f'x8_{step}')
                paired=path(f'candidate8_{n}')if step==n else None
                rc=api.verify(previous,rhs,trial,path('b8'),paired)
                assert rc==31142228,(rc,step)
                result[str(step)]='all rows'
        finally:
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(api._handle)
    a=config(f'density_oct/action{n}')
    h=digest(w/f'candidate8_{n}')
    assert h==a['sha256']
    for item in a['steps']:
        i=item['i']
        r=json.loads((here/f'reverse_r8_{i}.json').read_bytes())
        t=json.loads((here/f'r8_{i}.json').read_bytes())
        assert item['trial']==r['trial'] and item['last']==t['price']
    return dict(steps=result,candidate=h)
if __name__=='__main__':
    n=int(sys.argv[2])
    val=check(Path(sys.argv[1]),n)
    record(f'steps{n}',val)
    print(val)
