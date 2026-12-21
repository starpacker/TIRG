"""Check the signed test, exponential factors and zero-lag generator normalization."""
from finite import *
from math import factorial
def audit():
    # Independent alternating bracket.
    def exp(x):
        assert 0<x<1
        s=sum((-x)**j/factorial(j)for j in range(44))
        return s,s+x**44/factorial(44)
    data=read('density_tri_velocity/price')
    slots=base.slots
    assert slots.hex()==read('density_tri_visible/marked')['orientation']
    freq=[F(base.c.q[j],500)for j in slots];total=sum(freq)
    assert sum(x*y for x,y in zip(t,freq))==0
    for i,q in enumerate(freq):
        want=sum((v-q)*v for v in freq)/(25*total)
        assert t[i]==want
        u,v=sorted([q,total-q])
        r=exp(u*h);s=exp(v*h)
        d=data['terms'][i]
        for j in [0,1]:
            x=(r[j]-s[1-j])/(v-u)
            assert 0<x<h
            assert round(t[i]*x*d['level']/(h*data['gain']))==d['weight']
    # The common q-shift in base.steady vanishes for this test.
    S=Counter()
    for k,P in zip(t,base.steady()):
        for H,y in P.items():S[H]+=k*y/10**6
    dir=here.parent/'density_phase_audit'
    sys.path.insert(0,str(dir))
    import expand as ex
    assert list(base.c.X)==ex.V
    true=Counter()
    for i,b in enumerate(a):
        for H,x in ex.column(slots,5,[i]).items():true[H]+=b*x
    assert true==S
    assert S[b'']==F(read('density_tri_visible/marked')['mean'])
    x=len([k for k,v in true.items()if v])
    assert x==1520
    return dict(T=[str(x)for x in t],weights=[v['weight']for v in data['terms']],zero_lag=x)
if __name__=='__main__':
    res=audit()
    print(res)
    if '--store'in sys.argv:
        with (here/'audit.json').open('x')as f:json.dump(res,f,indent=1);f.write('\n')
    else:assert res==read('density_tri_velocity/audit')
