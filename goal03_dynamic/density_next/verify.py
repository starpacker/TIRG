"""Read-only checks of the exact time algebra and independent orbital normalization."""
import marked as k
import mass,identity
from tables import *
def load0(file):return json.loads((here/(file+'.json')).read_bytes())
def overlap(x,y):
    a,b=map(F,x)
    l,r=map(F,y)
    assert a<=r and b>=l,(x,y)
def basis():
    # Rebuild the norm in the full Wick basis, after the public conversion to micro-units.
    T=load0('endpoint')
    assert T['grid']==grid
    H=source()
    assert len(H)==T['full_wick'] and max(b-a for a,b in H.values())<=2
    g=T['ranges']['all']
    scale=10**31
    total=Counter()
    digits=10**55
    for w,(a,b) in H.items():
        if not w:
            overlap(g['center'],(F(a,scale),F(b,scale)))
            continue
        U=tuple(X[i]for i in w)
        assert total_momentum(U)==zero
        rotations={tuple(sorted(S))for S in zip(*(image(v) for v in U))}
        assert min(rotations)==U
        n=len(rotations)
        W=prod(fac(f)for f in Counter(w).values())
        weight=F(W*1000**len(U),n*prod(q(v)for v in U))
        y=weight*F(max(abs(a),abs(b)),scale)**2
        freq=F(sum(map(q,U)),1000)
        total[0]+=ceil(y*digits)
        total[1]+=ceil(y*digits/freq)
    for r,j in enumerate(['rms','Hminus']):
        y=F(g[j])
        assert (y-F('1e-19'))**2<=F(total[r],digits)<=(y+F('1e-19'))**2
    return len(H)
total_momentum=total
def probe():
    # One full rate list per arrival pattern. Compare the reverse-endpoint
    # Laurent formula with the direct simplex integration of x as a vertex.
    seen=set()
    counts=Counter()
    part={n:partitions(n)for n in (2,3,4)}
    coeffs0=0
    polynomials=0
    for (name,g,r),H,A in k.bank():
        counts[name]+=1
        coeffs0+=len(H)
        if (name,g)in seen:continue
        seen.add((name,g))
        C,P=k.reverse(A)
        polynomials+=sum(map(len,P.values()))
        n=len(r)
        y=bucket()
        for (_p,_E,low,U,V),value in part[n][g].items():
            a,b=price(U,V,low,r)
            insert(y,0,a,b,value*h**(n-1))
        u=sum(mass.exp0(t)*x for t,x in C.items())
        e=sum(abs(x)*2 for t,x in C.items())
        overlap(((u-e)/mass.S,(u+e)/mass.S),[F(w,grid)for w in y[0]])
    return dict(checked=len(seen),rows=counts,weighted_terms=coeffs0,reverse_monomials=polynomials)
def validate(out,groups):
    # The two trees and the deterministic support of the original roots
    # have separate unabridged Laurent computations.
    x=mass.report()
    y=identity.main()
    for family,section in x['trees'].items():
        D=section['endpoint']
        assert len(D)==sum(z==family for z,word in out)
        for (name,v),(a,b) in out.items():
            if name==family:overlap(D[str(v)],(F(a,grid),F(b,grid)))
    for family,stem in [('4g','GC'),('4b','BLC')]:
        a,b=out[family,pal]
        overlap(y['price'][str((stem,'reverse'))],(F(a,grid),F(b,grid)))
    return dict(small=x,unrotated=y)
def main():
    n=basis()
    out=coeffs()
    groups=summarize(out)
    assert entries(groups)==load0('coeff')
    E=load0('endpoint')
    assert json.loads(json.dumps(report(out,groups)))=={k:E[k]for k in ('unit','raw_terms','ranges')}
    r=validate(out,groups)
    r['fixed_probes']=probe()
    if '--write' in sys.argv:
        with (here/'diagnostics.json').open('x',encoding='utf8')as fp:json.dump(r,fp,indent=1)
    else:assert json.loads(json.dumps(r))==load0('diagnostics')
    print(json.dumps(dict(wick=n,tests=r['fixed_probes']),indent=1))
if __name__=='__main__':
    if '--full'in sys.argv:main()
    else:print('Wick rows',basis())
