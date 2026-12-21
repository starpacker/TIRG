"""Covariance product at the same time, with the two integrated arguments sharing K exactly."""
from motion import *
import ctypes as ct
import struct
from fractions import Fraction as Q
libfile=folder.parent/'density_phase_force'/'wick.c'
def compile_ext(td):
    s=(folder/'extend.c').read_text()
    original=libfile.read_text()
    primary='stats[8+d]++;'
    assert original.count(primary)==1
    src=original.replace('static int tag(int i){',s+'\nstatic int tag(int i){').replace(primary,primary+'\naddprod(d,h,z.lo,z.hi);')
    unit=Path(td)/'temp.c'
    unit.write_text(src,encoding='ascii')
    zig=Path(td).parent/'tirg22zig/ziglang/zig.exe'
    cc=[str(zig),'cc']if zig.is_file()else[os.getenv('CC','cc')]
    dst=Path(td)/('lib.dll'if os.name=='nt'else'lib.so')
    rr.subprocess.run(cc+['-O3','-fPIC','-shared',str(unit),'-o',str(dst)],cwd=td,check=True)
    a=ct.CDLL(str(dst))
    p=ct.c_void_p;d=ct.c_int
    a.force.argtypes=[p,p,p,d,d,d,p,p]
    a.setup_rank.argtypes=[d,p,p,p,p]
    a.setup_rank.restype=ct.c_uint64
    a.configure.argtypes=[p,p,d,p]
    a.counts.argtypes=[p]
    return a
def basis():
    v=gzip.decompress((folder.parent/'density_patch/operator.gz').read_bytes())
    n,=struct.unpack_from('<Q',v)
    den,H,C=json.loads(v[8:8+n])
    keys=[bytes.fromhex(x)for x in H]
    assert len(keys)==11593 and keys[0]==b''
    weight=[len({bytes(sorted(h.translate(g)))for g in rr.c.trans})for h in keys]
    blob=gzip.decompress((folder.parent/'density_hist_six/orbit.gz').read_bytes())
    n=165966
    assert len(blob)==n*7
    keys.extend(blob[i:i+6]for i in range(0,6*n,6))
    weight.extend(blob[6*n:])
    assert sum(weight)==1+1+62+1178+25491+467909+7649598
    return keys,weight
h=Q('.004')
a0,b0=old.q[old.c],old.q[old.a]+2*old.q[old.d]
J0=old.area(h,a0,b0)
@cache
def average(rate,ignored):
    u=Q(rate,500)
    assert 0<u*h<2
    r=sum((-h)**k*sum(a0**i*b0**j*u**(k-i-j)for i in range(k+1) for j in range(k-i+1))/fac(k+3) for k in range(20))*h**3
    high=r+h**23*sum(a0**i*b0**j*u**(20-i-j)for i in range(21) for j in range(21-i))/fac(23)
    assert 0<r<high<J0[0]
    return Q(r*10**25//J0[1],10**25),Q(ceil(high*10**25/J0[0]),10**25)
def word(h):
    v=1
    for i in h:v=(v<<7)+i
    return v
def send(L,col,buf):
    raw=bytearray()
    labels=[]
    counts=Counter()
    # X carries G0 for A_w and -F0 for B_w
    for H,b in words('G' if col=='F'else'F').items():
        for t in range(len(H)+1):
            for C in combinations(range(len(H)),t):
                R=tuple(rr.c.id0[x]for i,x in enumerate(H)if i not in C)
                V=tuple(sorted((rr.c.id0[old.neg(H[i])]for i in C)))
                a=prod(fac(q)for q in Counter(V).values())/prod((old.q[H[i]]for i in C),start=Q(1))
                y=a*b*rr.S*(1 if col=='F'else -1)
                assert R==tuple(sorted(R))
                raw.extend(struct.pack('<qq5sB10x',y//1,ceil(y),bytes(R),len(R)))
                labels.append(word(V))
    assert len(raw)==len(labels)*32
    print(col,len(labels),flush=True)
    L.configure(bytes(raw),struct.pack('<%dQ'%len(labels),*labels),len(labels),buf)
def produce():
    keys,w=basis()
    out=ct.create_string_buffer(32*len(keys))
    pr={}
    import packet
    previous=packet.decay
    packet.decay=average
    with tempfile.TemporaryDirectory(prefix='tirg-mlag-')as td:
        L=compile_ext(td)
        try:
            n=L.setup_rank(len(keys),b''.join(h.ljust(6,b'\xff')for h in keys),bytes(w),
                     b''.join(g[:123]for g in rr.c.trans),struct.pack('<123i',*rr.c.w))
            assert n+1==sum(w)
            for tag in ('F','G'):
                send(L,tag,out)
                B,stats=rr.collect(L,tag)
                counts=(ct.c_uint64*8)()
                L.counts(counts)
                print(tag,counts[:],flush=True)
                pr[tag]=dict(pack=pack(B),stats=stats,products=counts[:])
        finally:
            packet.decay=previous
            L.finish()
            if os.name=='nt':
                import _ctypes
                _ctypes.FreeLibrary(L._handle)
    return out.raw,pr
if __name__=='__main__':
    raw,pr=produce()
    both=struct.pack('<i',len(raw))+raw+json.dumps(pr).encode()
    f=folder/'same.gz'
    if '--write'in sys.argv:
        with f.open('xb')as fp:fp.write(gzip.compress(both,mtime=0))
    else:assert both==gzip.decompress(f.read_bytes())
