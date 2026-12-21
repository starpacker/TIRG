"""Independent checks against the earlier labelled Wick implementation."""
from quick import *
def check():
    cols,coeff=assemble_input()
    got={}
    for index in [0,7,27,30,57,101]:
        H=cols[index]
        b={k:v for k,v in column(H).items() if v}
        c={enc(k):floor_int(v*B) for k,v in S.action(dec(H)).items() if v}
        assert b==c
        for k in c:
            assert dec(k)==S.canon(dec(k))
            assert S.var(dec(k))==F(mul(k)*500**len(k),orbit(k)*prod(q[i] for i in k))
        got[index]=dict(word=H.hex(),outputs=len(b))
        S.first.cache_clear()
        S.canon.cache_clear()
        S.var.cache_clear()
    n=0
    seen=set()
    for u in cols:
        # All possible signed rotation images of every input use identical labels.
        a=set(tuple(sorted(u.translate(g))) for g in trans)
        assert len(a)==orbit(u) and min(a)==tuple(u)
        assert all(canon(bytes(x))==u for x in a)
        seen.update(a)
        n+=len(a)
    assert len(seen)==n
    return dict(checked_columns=got,all_input_images=n,labels=len(cols),no_duplicates=True)
if __name__=='__main__':print(json.dumps(check(),indent=1))
