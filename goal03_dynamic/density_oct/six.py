"""Feed both sixth-order tests and the remaining physical source to the octets."""
from generate import *
def joined6(work):
    meta=json.loads((here/'sources.json').read_bytes())[0]
    assert meta['n']==6 and digest(work/'source6')==meta['sha256']
    coeff={h[:6]:int.from_bytes(z,'little',signed=True)for h,z in record.iter_unpack((work/'source6').read_bytes())}
    for data in (trial(),recover()):
        for h,x in data.items():coeff[h]=coeff.get(h,0)+500*x//c.rate(h)
    assert len(coeff)==165966
    return b''.join(record.pack(h,z.to_bytes(16,'little',signed=True))for h,z in sorted(coeff.items()))
def run6(w):
    assert digest(w/'b8')==json.loads((folder8/'basis.json').read_bytes())['b8']
    raw=joined6(w)
    api=library(w,'six')
    api.lift.argtypes=[ct.c_void_p,ct.c_char_p,ct.c_char_p,ct.c_void_p]
    info=(ct.c_uint64*3)()
    try:
        rc=api.lift(raw,os.fsencode(w/'b8'),output(w,'lift6'),info)
        assert not rc,(rc,list(info))
    finally:close(api)
    assert (w/'lift6').stat().st_size==31142228*24
    return dict(updates=info[0],radius=info[1],nonzero_centers=info[2],
                source=hashlib.sha256(raw).hexdigest(),sha256=digest(w/'lift6'))
if __name__=='__main__':print(json.dumps(run6(Path(sys.argv[1])),indent=1))
