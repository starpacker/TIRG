"""Resolution ceilings for the revised jump and unchanged B passive formula."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'floor'))
from diagnostic import terms,anchors,rr,iv,R,F
from price_a import corrected

def test(ua,ub):
    old,b=terms()
    iv.dps=44
    a=corrected()['lag']
    assert old>a>R('.0045677282')
    print('revised A passive',a)
    print('fixed upper quotes',ua,ub)
    for name,x,y in anchors():
        la=2*rr(x)**2/a
        lb=2*rr(y)**2/b
        wa=iv.log(rr(ua)/la)
        wb=iv.log(rr(ub)/lb)
        print(name)
        print('  ceilings of lower endpoints',float(la.b),float(lb.b))
        print('  floors log A, B, R',*[float(t.a) for t in (wa,wb,wa+2*wb)])
        print('  signal factors at each fixed upper',*[float(iv.exp(t/2).a) for t in (wa,wb)])
        if name=='signed anchors':
            assert la<R('3.772e-8') and lb<R('4.893e-5')
        if name.startswith('same integer'):
            assert la<R('3.897e-8') and lb<R('5.039e-5')
if __name__=='__main__':
    test(*(sys.argv[1:] or ['.0034384722','.0103871893']))
