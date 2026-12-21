"""Balanced two-leg incidence stream and two global weighted counts."""
from generate import *
def checks(w):
    cfg=json.loads((folder8/'basis.json').read_bytes())
    for n in ('b6','b8'):assert digest(w/n)==cfg[n]
    assert digest(w/'out7')==json.loads((place/'checked.json').read_bytes())['sha256']
def edges(w):
    checks(w)
    api=library(w,'edges')
    api.edges.argtypes=[ct.c_char_p]*4+[ct.c_void_p]
    info=(ct.c_uint64*5)()
    try:
        rc=api.edges(*(os.fsencode(w/f)for f in ('b6','out7','b8')),output(w,'edges8'),info)
        assert not rc,(rc,list(info))
    finally:close(api)
    assert (w/'edges8').stat().st_size==8*(64606353+info[0])
    return dict(edges=info[0],sevens=info[1],weighted=info[2],weighted7=info[3],mass48=info[4],
                sha256=digest(w/'edges8'))
if __name__=='__main__':print(json.dumps(edges(Path(sys.argv[1])),indent=1))
