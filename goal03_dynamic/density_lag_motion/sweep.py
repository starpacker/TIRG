from same import *
import time
def compile_high(td):
    s=(folder/'sweep.c').read_text()
    original=libfile.read_text()
    primary='stats[8+d]++;'
    assert original.count(primary)==1
    src=original.replace('static int tag(int i){',s+'\nstatic int tag(int i){').replace(primary,primary+'\nstore(d,h,z.lo,z.hi);')
    unit=Path(td)/'temp.c';unit.write_text(src,encoding='ascii')
    zig=Path(td).parent/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
    dst=Path(td)/('lib.dll'if os.name=='nt'else'lib.so')
    rr.subprocess.run(cc+['-O3','-fPIC','-shared',str(unit),'-o',str(dst)],cwd=td,check=True)
    a=ct.CDLL(str(dst))
    p=ct.c_void_p;d=ct.c_int
    a.force.argtypes=[p,p,p,d,d,d,p,p]
    a.configure.argtypes=[p,p,d,p]
    a.init_hi.argtypes=[p,p,d]
    a.run_hi.argtypes=[d,d,d]
    a.finalize.argtypes=[d,d,p,p]
    return a
def generate_hi(M=32,quick=False):
    import packet
    previous=packet.decay;packet.decay=average
    start=time.monotonic()
    from static_motion import body
    src=body()[1]
    a={}
    with tempfile.TemporaryDirectory(prefix='tirg-rmotion-')as td:
        L=compile_high(td)
        try:
            L.init_hi(b''.join(g[:123]for g in rr.c.trans),struct.pack('<123i',*rr.c.q),M)
            for i,col in enumerate('FG'):
                B,st=rr.collect(L,col)
                assert src[col]['pack']==pack(B) and src[col]['stats']==st
                L.close_row(i)
            both=[]
            for i,col in enumerate('FG'):
                class Capture:
                    def configure(self,*args):both.append(args)
                send(Capture(),col,None)
            for n in (7,8):
                v=[]
                for b in range(min(2,M) if quick else M):
                    L.begin_table()
                    for i in range(2):
                        L.configure(*both[i])
                        t=L.run_hi(b,n,i)
                        assert t>=0,(n,b,i)
                    count=(ct.c_uint64*2)()
                    buf=ct.create_string_buffer(16)
                    L.finalize(n,b,count,buf)
                    row=[*count[:],int.from_bytes(buf.raw,'little',signed=True)]
                    assert row[-1]>0
                    print(n,b,*row[:2],float(F(row[2],10**30)),round(time.monotonic()-start,1),flush=True)
                    v.append(row)
                a[str(n)]=v
        finally:
            L.release_hi()
            packet.decay=previous
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(L._handle)
    return a
if __name__=='__main__':
    quick='--quick'in sys.argv
    data=generate_hi(32,quick)
    path=folder/'sweep.json'
    if not quick:
        if '--write'in sys.argv:
            with path.open('x')as fp:json.dump(data,fp,indent=1);fp.write('\n')
        else:assert json.loads(path.read_bytes())==data
