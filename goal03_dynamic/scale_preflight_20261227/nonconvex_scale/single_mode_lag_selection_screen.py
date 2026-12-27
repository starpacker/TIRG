"""Same formal lambda*g² single-mode signed moment at four lags.
Actual stationary projected-current theorem is independent of this numerical screen."""
from quartic_mixed_physical_response_matching import *
def test(d):
    k=(1,2,0);z=tuple(-x for x in k)
    o=((z,0),(z,0),(k,0),(k,d));r=tuple((k,d-t)for k,t in o)
    t=time.time();a=mon2(o,1,2)-mon2(r,1,2);b=mon2(o,0,2)-mon2(r,0,2)
    return dict(lag=d*.004,mixed=a,gaussian=b,mixed_over_t3=a/(d*.004)**3,seconds=time.time()-t)
if __name__=='__main__':
    from multiprocessing import Pool
    with Pool(4)as p:rows=p.map(test,[1,2,3,4])
    print(rows,flush=True);Path(__file__).with_suffix('.json').write_text(json.dumps(dict(scope='formal lambda*g² comparison single-mode two-time lag scaling, not finite physical g or lambda=1',rows=rows),indent=2)+'\n')
