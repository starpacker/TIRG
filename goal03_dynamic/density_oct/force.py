"""A fully signed eighth-order source from the physical generator."""
from generate import *
def loaded(w):
    sc=json.loads((here/'sources.json').read_bytes())[1:]
    z7,z8=[(w/f'source{n}').read_bytes()for n in (7,8)]
    for x,qm in zip((z7,z8),sc,strict=True):
        assert hashlib.sha256(x).hexdigest()==qm['sha256']
    data=bytearray()
    for (H,*_),(x,*_)in joined(w):
        v=int.from_bytes(x,'little',signed=True)
        data.extend((500*v//c.rate(H)).to_bytes(16,'little',signed=True))
    assert len(data)==16*2361188
    return z7,z8,bytes(data)
def validate(w):
    for k,f in [('basis','b8'),('six','lift6'),('edges','edges8')]:
        expected=json.loads((folder8/f'{k}.json').read_bytes())
        assert digest(w/f)==expected['b8'if k=='basis'else 'sha256']
def paths(w,*names):return [os.fsencode(w/n)for n in names]
def run8(w):
    lower=loaded(w)
    validate(w)
    api=library(w,'force')
    api.forcing.argtypes=[ct.c_char_p]*5+[ct.c_void_p]*3+[ct.c_int64]
    try:
        rc=api.forcing(*paths(w,'out7','b8','edges8','lift6'),output(w,'rhs8'),*lower,c.S.lin*S//1)
        assert not rc,rc
    finally:close(api)
    assert (w/'rhs8').stat().st_size==31142228*24
    return dict(unit='1e-6',trial7_divided=hashlib.sha256(lower[2]).hexdigest(),sha256=digest(w/'rhs8'))
if __name__=='__main__':print(json.dumps(run8(Path(sys.argv[1])),indent=1))
