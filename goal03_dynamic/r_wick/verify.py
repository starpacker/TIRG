"""Independent degree and normalization diagnostics for the R comparison."""
from basis import *
import bound,bins
from math import prod
def terminal():
    answer=json.loads((here/'checked.json').read_bytes())
    assert bound.run()==answer
    c=list(map(F,answer['square_norms']))
    h=[list(map(F,r)) for r in answer['partial_peak']]
    # Independently sort the three scalar degrees, then recover graph edges.
    cycles=0
    cost=old=empty=F()
    for i in range(11):
        for j in range(i,11):
            for k in range(j,min(i+j,10)+1):
                p=i+j+k
                if p%2:continue
                u,v,w=[p//2-m for m in (i,j,k)]
                axes=6//prod(factorial(z) for z in Counter([i,j,k]).values())
                den=factorial(u)*factorial(v)*factorial(w)
                gamma=up(F(factorial(i)*factorial(j)*factorial(k),den**2))
                base=gamma*axes*c[i]*c[j]*c[k]
                selected=base*min(h[i][w]/c[i],h[j][w]/c[j],h[k][v]/c[k])
                cost+=selected;old+=base
                if w==0:empty+=selected
                cycles+=axes
    assert cycles==answer['triples']==381
    assert out(cost)==answer['moment6'] and out(old)==answer['moment6_scalar']
    assert out(empty)==answer['no_cycle']
    print('Ordered reference graph prices agree with unordered diagram counts.')

def probe():
    import importlib.util
    path=here.parent/'p_wick'
    sys.path.insert(0,str(path))
    spec=importlib.util.spec_from_file_location('old_probe',path/'audit.py')
    old=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(old)
    # Old 03R.15 shell indices and ordinary derivatives of the shifted
    # comparison matrix, using neither our signed coefficients nor bins.
    def shifted(z):
        N,D,H,R1=old.noise(z)
        return R1+H@(old.Q*z)
    probes=[old.m.pack(np.cos(.7+np.arange(123)*.98))/(2*np.sqrt(old.Q)),
            .49/np.sqrt(old.Q)]
    t=np.arange(-2,4)/2.
    expect=[np.linalg.solve(np.vander(t,6,increasing=True),
                 np.stack([shifted(u*z) for u in t])) for z in probes]
    count=Counter()
    errs=np.zeros((2,6))
    def test(i,n,w,x,f):
        # Independent agreement of total number of ordered words.
        count[n]+=int(np.sum(factorial(n)//f))*representatives[i]
        multiplicity=factorial(n)//f
        for j,z in enumerate(probes):
            u=np.prod(z[w],axis=0)*multiplicity
            val=np.sum(u*(x.l+x.h)/(2*S))
            width=np.sum(abs(u)*(x.h-x.l)/(2*S))
            gap=abs(val-expect[j][n,i])
            assert gap<=width+1e-11,(n,i,j,gap,width)
            errs[j,n]=max(errs[j,n],gap)
    assert bins.run(test)==bound.doc
    cells=Counter({0:1})
    # Balanced radix 41 suffices for six independent legs, |coordinate|<=18.
    points=list(map(int,XYZ@np.array([1681,41,1])))
    for n in range(6):
        nxt=Counter()
        for i,m in cells.items():
            for k in points:nxt[i+k]+=m
        assert nxt[0]==count[n]
        cells=nxt
    print('Verified all 51 representative coefficients at two prescribed shifts.')
    print('Max midpoint discrepancies within half widths + 1e-11')
    print(errs)
    print('Ordered words by degree',dict(count))

if __name__=='__main__':
    terminal()
    if '--full' in sys.argv:probe()
