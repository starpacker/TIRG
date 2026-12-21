"""Independent reverse check of selected sixth-order coefficients."""
from six import *
def rows():
    with gzip.open(here/'words6.json.gz','rt',encoding='ascii') as fp:return json.load(fp)
def run():
    rank.install()
    data=rows()
    old=qk.assemble_input()[1]
    chosen={}
    heavy={}
    bins=Counter()
    for prev,txt,l,r in data:
        H=bytes.fromhex(txt)
        l,r=F(l),F(r)
        assert H==qk.canon(H) and qk.mom(H)==s.zero and prev==(H in old) and l*r>0
        if prev:chosen[H]=(l,r)
        else:
            z=H.count(qk.Z)
            w=F(qk.mul(H)*500**7,qk.orbit(H)*prod(qk.q[i] for i in H)*qk.rate(H))
            val=w*max(l*l,r*r)
            bins[z]+=1
            if z not in heavy or val>heavy[z][0]:heavy[z]=(val,H,l,r)
    for value,H,l,r in heavy.values():chosen[H]=(l,r)
    targets={T:H for H in chosen for T in s.orbit(qk.dec(H))}
    targets[(s.zero,)*3]=b'pure'
    a=s.data(targets)
    z=a.pop(b'pure',c.I(F()))
    pure=[s.end(F(z.a,c.SCALE),False,31),s.end(F(z.b,c.SCALE),True,31)]
    assert set(a)==set(chosen)
    for H,(l,r) in chosen.items():assert l<=F(a[H].a,c.SCALE)<=F(a[H].b,c.SCALE)<=r
    return dict(full_rows=len(data),reverse_checked=len(chosen),target_images=len(targets)-1,
             pure_zero_cubic=pure,
             selected=[H.hex() for H in sorted(chosen)],new_by_zero=dict(sorted(bins.items())))
if __name__=='__main__':print(json.dumps(run(),indent=1))
