"""Joint moments of all three visible modes, with coincident Fourier words merged."""
from moments import *
import rate
def joint(camera,sign):
    ks=[(1,0,0),(1,1,0),(1,2,0) if camera=='A' else (2,1,0)]
    layers=[split(fibers(k,sign))for k in ks]
    B={};v={};lo=0
    for d in range(7):
        g=sum((s[d]for s in layers),[])
        H,V,L=arrays(g,d)
        B[d],v[d],w=masses(d,H,V,L)
        lo+=w
        del H,V,L
    hi=sum(v.values())
    v8=walk(B)
    price=2*ur(hi+F(rate.tail['sigma'])*ur(v8-lo**2))
    return dict(half_squared_fourth_lower=out(lo),half_squared_fourth_upper=out(hi),
                half_squared_eighth=out(v8),norm4_squared=out(price),ranks={str(i):out(x)for i,x in v.items()})
def values():
    m.verify_projection()
    ans={}
    for camera in 'AB':
        a,b=(joint(camera,sign) for sign in (1,-1))
        p,n=(F(x['norm4_squared'])for x in (a,b))
        h=rate.run(p,n)
        assert F(h['history'])<F(rate.load('checked.json')['history'])
        ans[camera]=dict(plus=a,minus=b,**h)
        print(camera,h,flush=True)
    return ans
if __name__=='__main__':
    records=values()
    f=base/'joint.json'
    if '--store' in sys.argv:
        with f.open('x')as w:json.dump(records,w,indent=1);w.write('\n')
    else:assert records==json.loads(f.read_bytes())
