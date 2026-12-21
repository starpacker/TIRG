"""Back transfer to six from the seventh trial, independently of its residual."""
from solve import *
def joined(work):
    raw=(work/'out7').read_bytes()
    ans=(work/'ans7_7').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads((place/'checked.json').read_bytes())['sha256']
    assert hashlib.sha256(ans).hexdigest()==json.loads((folder/'checked.json').read_bytes())['sha256']
    return zip(row7.iter_unpack(raw),pair.iter_unpack(ans),strict=True)
def input7(work):
    buf=bytearray()
    for (H,*_),(x,*_)in joined(work):
        v=int.from_bytes(x,'little',signed=True)
        if v:
            t=v*500//c.rate(H)
            buf.extend(record.pack(H,t.to_bytes(16,'little',signed=True)))
    return bytes(buf)
def total(work):
    api=compile_at(work)
    try:
        init(api)
        inc=emit(api,input7(work),7)
        api.release6()
    finally:
        if os.name=='nt':
            import _ctypes
            _ctypes.FreeLibrary(api._handle)
    output={'increment':price(inc)}
    for H,z,e,n in fmt.iter_unpack(gzip.decompress((base/'residual.gz').read_bytes())):
        x,y,k=inc.get(H,(0,0,0))
        inc[H]=x+int.from_bytes(z,'little',signed=True),y+e,k+n
    raw=b''.join(fmt.pack(H,z.to_bytes(16,'little',signed=True),e,k)for H,(z,e,k)in sorted(inc.items()))
    if '--save'in sys.argv:
        with (work/'back6').open('xb')as f:f.write(raw)
    E=F(json.loads((folder.parent/'density_high/summary.json').read_bytes())['bands']['144']['energy'])
    output['combined']=price(inc)
    output['sha256']=hashlib.sha256(raw).hexdigest()
    output['physical']=root(E*F(output['combined']['negative'])**2)
    return output
if __name__=='__main__':print(json.dumps(total(Path(sys.argv[1])),indent=1))
