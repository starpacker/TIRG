from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_hist_eight'))
from source8 import *
def extend(cap):
    with tempfile.TemporaryDirectory(prefix='histextra-')as td:
        zig=Path(tempfile.gettempdir())/'tirg22zig/ziglang/zig.exe'
        cc=[str(zig),'cc']if zig.exists()else[os.getenv('CC','cc')]
        dst=Path(td)/('list.dll'if os.name=='nt'else'list.so')
        subprocess.run(cc+['-O3','-shared','-fPIC',str(home/'list.c'),'-o',str(dst)],cwd=td,check=True)
        lib=ct.CDLL(str(dst))
        lib.init.argtypes=[ct.c_void_p]*3
        lib.extra.argtypes=[ct.c_int]*3+[ct.c_void_p]
        assert lib.init(struct.pack('<123i',*(x+64*y+4096*z for x,y,z in M.K)),
           struct.pack('<123i',*(1487+4500*j for j in Q)),b''.join(maps))==0
        for n,m in cap.items():
            buf=ct.create_string_buffer(12*2000000)
            num=lib.extra(n,m,2000000,buf)
            assert num>=0,num
            rows=[k for k, in struct.iter_unpack(str(n)+'s',buf.raw[:num*n])]
            print(n,num,sorted(Counter(map(power,rows)).items()),flush=True)
            yield from rows
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(lib._handle)
if __name__=='__main__':
    words=list(extend({j:int(sys.argv[1])for j in range(7,13)}))
    print('total',len(words),flush=True)
