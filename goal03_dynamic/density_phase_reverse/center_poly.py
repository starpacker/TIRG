"""Polynomial center of the Hodge ball, including the two spectator factors."""
from direct import *
sys.path.insert(0,str(base.parent/'hodge_force'))
import check as hodge
from itertools import combinations_with_replacement
@lru_cache(None)
def poly(k):
    out=Counter()
    for deg in range(1,5):
        for W in combinations_with_replacement(K,deg-1):
            i=k
            for p in W:i=diff(i,p)
            if i not in K or W and i<W[-1]:continue
            H=W+(i,)
            y=hodge.kernel(k,H)
            if y: out[H]=y*fac(deg)/prod(fac(j)for j in Counter(H).values())
    return out
def center(W):
    out=Counter()
    for k,R in legs(W):
        z=poly(k)
        for p in R:
            new=Counter()
            for H,x in z.items():
                new[tuple(sorted(H+(p,)))]+=x
                if neg(p)in H:
                    j=H.index(neg(p))
                    new[H[:j]+H[j+1:]]+=x*H.count(neg(p))/q[p]
            z=new
        out.update(z)
    return out
def calculate():
    hodge.verify_projection();assert not hodge.raw
    out={}
    for label,W in [('F',X),('G',Y)]:
        out[label]=value(center(W))
        print(label,out[label],flush=True)
    A=load('density_multiplier_t/inputs.json')['moments']
    for i,key in [(a,'(0, 0, 1)'),(c,'(0, 1, 2)'),(d,'(0, 1, 1)')]:
        val=cov(poly(i))
        assert val<=F(A[key]['2'])**2
        assert F(A[key]['2'])**2-val<F(1,10**18)
    return out
if __name__=='__main__':
    z=calculate();f=base/'center.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as fp:json.dump(z,fp,indent=2);fp.write('\n')
    else:assert z==json.loads(f.read_bytes())
