"""Whole feedback from the second seventh-rank test."""
from reduce7 import *
from importlib.util import spec_from_file_location,module_from_spec
def pairdata(w):
    x,y=(w/'out7').read_bytes(),(w/'ans7b').read_bytes()
    assert hashlib.sha256(x).hexdigest()==json.loads((place/'checked.json').read_bytes())['sha256']
    assert hashlib.sha256(y).hexdigest()==json.loads((cwd/'checked.json').read_bytes())['sha256']
    assert len(x)==len(y)==40*2361188
    return x,y
def low(w):
    spec=spec_from_file_location('patch7',cwd.parent/'density_seven_low/project.py')
    m=module_from_spec(spec)
    spec.loader.exec_module(m)
    x,y=pairdata(w)
    rows,hits=m.native(x,y)
    result=[[H.hex(),a,b]for H,(a,b) in sorted(rows.items())]
    v=json.dumps(result,separators=(',',':')).encode()
    p=cwd/'returned.json.gz'
    if '--store'in sys.argv:
        with p.open('xb')as fp:fp.write(gzip.compress(v,mtime=0))
    else:assert v==gzip.decompress(p.read_bytes())
    return dict(scale=m.grid,paths=hits,summary=m.analyze(rows))
def six(w):
    x,y=pairdata(w)
    a=bytearray()
    for (H,*_),(z,*_)in zip(row7.iter_unpack(x),pair.iter_unpack(y),strict=True):
        v=int.from_bytes(z,'little',signed=True)*500//c.rate(H)
        a.extend(record.pack(H,v.to_bytes(16,'little',signed=True)))
    del x,y
    api=compile_at(w)
    try:
        init(api)
        out=emit(api,bytes(a),7)
        api.release6()
    finally:close(api)
    raw=gzip.decompress((cwd.parent/'density_third/residual.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==json.loads((cwd.parent/'density_third/checked.json').read_bytes())['residual_sha256']
    for h,z,e,k in fmt.iter_unpack(raw):
        a,b,t=out.get(h,(0,0,0))
        out[h]=(a+int.from_bytes(z,'little',signed=True),b+e,t+k)
    return price(out)
if __name__=='__main__':
    print(json.dumps(dict(low=low(Path(sys.argv[1])),six=six(Path(sys.argv[1]))),indent=1))
