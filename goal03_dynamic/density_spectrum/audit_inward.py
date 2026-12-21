"""Rebuild selected directed output coefficients by a Cartesian group action."""
import sys
from pathlib import Path
base=Path(__file__).resolve().parent
sys.path.insert(0,str(base.parent/'density_oct_check'))
from independent import *
def inspect(w):
    file=w/'intersect18'
    assert digest(file)==config('density_spectrum/intersect')['sha256']
    # Bucket zero contains the all-uniform targets. Check the first nonzero of
    # each (degree, frequency, number of uniform modes) among its rows.
    with (w/'intersect18').open('rb')as f:
        n=22068
        keys=f.read(16*n);rec=f.read(32*n)
    refs={}
    for (s,),(z,r,u,o,n)in zip(struct.iter_unpack('16s',keys),struct.iter_unpack('<16s4i',rec),strict=True):
        a=int.from_bytes(z,'little',signed=True)
        k=n,r,s[0]
        if k in refs or not a:continue
        H=bytes(sorted([v-1 for v in s[1:]if v]+[61]*s[0]))
        assert total(H)==Z and n==len(H) and rate(H)==r
        assert u==multi(H) and o==len(orbit(H)) and H==min(orbit(H))
        refs[k]=(H,a)
    needed=set()
    mat={}
    for H,target in refs.values():
        terms=Counter()
        for r in ([2,3] if len(H)==9 else [3]):
            for A in set(combinations(H,r)):
                x=num.get(total(A))
                if x is None:continue
                V0=bytes(list((Counter(H)-Counter(A)).elements())+[x])
                images=orbit(V0);u=min(images)
                strength=-250 if r==3 else -618-270*sum(a*b for a,b in zip(*(V[i]for i in A)))
                terms[u]+=strength*(48//len(images))*V0.count(x)*len(set(permutations(A)))
                needed.add(u)
        mat[H]=(target,terms)
    found={}
    for n in (7,8):
        p=w/f'signed{n}'
        assert digest(p)==config('density_signed/selection'+('7' if n==7 else ''))['sha256']
        with p.open('rb')as f:
            while part:=f.read(32*65536):
                rows=np.frombuffer(part,dtype='u1').reshape(-1,32)
                for H,v in struct.iter_unpack('<8s8x16s',rows[rows[:,15]<=18].tobytes()):
                    if H[:n]in needed:found[H[:n]]=int.from_bytes(v,'little',signed=True)
    for z,terms in mat.values():assert z==sum(found.get(h,0)*c for h,c in terms.items())
    assert len(mat)>30
    return dict(rows=len(mat),incoming=len(needed),present=len(found),values=[[h.hex(),z]for h,(z,_)in sorted(mat.items())])
if __name__=='__main__':print(json.dumps(inspect(Path(sys.argv[1])),indent=1))
