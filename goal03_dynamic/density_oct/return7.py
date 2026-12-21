"""Seventh-order image of the octet trial, prior to any new cancellation."""
from force import *
def back(w,n):
    assert digest(w/f'x8_{n}')==json.loads((folder8/f'action{n}.json').read_bytes())['steps'][-1]['trial']
    assert digest(w/'out7')==json.loads((place/'checked.json').read_bytes())['sha256']
    validate(w)
    api=library(w,'return7')
    api.drop7.argtypes=[ct.c_char_p]*5+[ct.c_int64,ct.c_void_p]
    info=(ct.c_uint64*4)()
    try:
        rc=api.drop7(*paths(w,f'x8_{n}','edges8','out7','b8'),output(w,f'back7_{n}'),c.S.bias*S//1,info)
        assert not rc,rc
    finally:close(api)
    assert info[0]==2361188 and info[2]==15958033
    def rows():
        with (w/f'back7_{n}').open('rb')as f:
            while b:=f.read(2000000):yield b
    return dict(uniform=info[0],bias=info[1],headers=info[2],links=info[3],price=evaluate(rows()))
if __name__=='__main__':print(json.dumps(back(Path(sys.argv[1]),int(sys.argv[2])),indent=1))
