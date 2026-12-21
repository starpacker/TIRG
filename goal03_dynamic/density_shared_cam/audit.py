"""Check the mixed inverse entries from the other side and both radius limits."""
from paired import *
def test():
    rows=read('density_extra_freq/vectors')['inverse']
    assert len(rows)==5 and all(len(row)==7959 for row in rows)
    lo=[];size=10**30*(1<<40)
    for y,orig,dy in zip(rows,Y,EY):
        val=F(sum(u*x for u,x in zip(y,cam['rhs'])),size)
        error=F(sum(abs(u)*v for u,v in zip(y,cam['radii'])),size)
        error+=rt(F(sum(u*u for u in y),10**36))*F(checked['linear_residual'])
        assert abs(val-orig)<=dy+error
        lo.append([up(abs(val-orig)),up(dy+error)])
    assert abs(camera(F(),F(),F())-C1)<F('1e-11')
    assert abs(radius(v,l,t,s)-C0)<F('1e-15')
    # Check each possible compact frequency independently of the sparse generator.
    for n in range(5):
        for k in range(9*n+1):
            lam=F(1487*n,500)+9*k
            if not lam:continue
            assert lam!=144
            def diff(k,ell):
                d=lam-144+(ell*lam/k if lam>144 else 0)
                return (2*((k+ell)*lam-144*k)/d-2*k)/ell
            assert diff(k0,ell0)==diff(k1,ell1)
    # An independently rounded price using a Young multiplier, with no optimization.
    results={}
    for q0,row in read('density_shared_cam/paired')['prices'].items():
        theta=F(row['params'][0],GRID)
        den=sum(x*x for x in cost)+F(q0)/(theta*p)
        z=rt(F(row['radius2'])/den)
        alt=F(row['offset'])+z*den/2+F(row['radius2'])/(2*z)
        assert F(row['total'])-F('1e-13')<alt<F(row['total'])+F('1e-13')
        results[q0]=up(alt)
    return dict(mixed_error_and_budget=lo,alternative=results)
if __name__=='__main__':
    out=test()
    print(json.dumps(out,indent=1))
    path=root/'audit.json'
    if '--write'in sys.argv:
        with path.open('x',encoding='ascii')as g:json.dump(out,g,indent=1);g.write('\n')
    else:assert out==json.loads(path.read_bytes())
