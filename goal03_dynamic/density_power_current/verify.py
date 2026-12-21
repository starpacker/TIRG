"""Independent identity checks for the static source, and a low-cost floating screen."""
from static import *
from curvature import curl
def gradient(K):
    q=[v+F('2.974')for v in K]
    return -F('.412')+F(sum(K),100)-sum(x*y for x,y in zip(K,q))/(50*sum(q))
def response(h):
    n=len(h)
    z=[F(c.q[i],500) for i in h]
    if n==1:a=c.S.bias
    elif n==2:a=c.S.lin
    elif n==3:a=2*gradient([y-F('2.974')for y in z])
    elif n==4:a=-1
    else:a=0
    return a/prod(z)
def analytic(name):
    a,b=[modes[h]for h in name]
    K=lambda k:9*sum(x*x for x in k)
    i,j=map(K,(a,b));m=F('2.974')
    u=lambda t:-t*m/(50*(2*t+3*m))
    t=-F('.412')*(u(j)-u(i))/m
    for s in (-1,1):
        l=K(tuple(x+s*y for x,y in zip(a,b)))
        if l<=81:t+=F(i-j,50)*gradient([i,j,l])/(m+l)
    return 16*t/((i+m)*(j+m)*(i+j+2*m))
def check(name):
    H=c.canon(words(name))
    # The two weighted partial derivatives recombine into L(U_H).
    derivative=c.column(H)
    derivative[H]+=c.rate(H)*(c.B//500)
    assert source(name,True)=={h:z for h,z in derivative.items()if z}
    p=source(name)
    assert sum(float(abs(z))for z in p.values())>0
    assert sum(response(h)*z for h,z in p.items())==analytic(name)
    # The coefficient of eta is zero. Every retained source has positive rank.
    assert not p.get(b'')
    ans=pilot(name)
    assert abs(ans['5']['center']-ans['check'])<1e-8
    return dict(eta2=float(1e6*analytic(name)),**ans)
def tests():
    assert source('dc')==source('de')
    return {name:check(name)for name in pairs[:4]}
if __name__=='__main__':
    m=tests()
    print(json.dumps(m,indent=1))
    path=here/'screen.json'
    if path.exists():
        for k,b in json.loads(path.read_bytes()).items():
            for key in ('3','4','5'):
                np.testing.assert_allclose(m[k][key]['by'],b[key]['by'],rtol=1e-8,atol=1e-10)
            for key in ('eta2','check','six_nega'):
                assert abs(m[k][key]-b[key])<1e-8
    if '--hodge' in sys.argv:
        sys.path.insert(0,str(here))
        from anchor import compiled,check as low
        from sym import project
        from second import hodge
        key='ad'
        _,y,_=hodge(key)
        assert abs(sum(float(response(h)*v)for h,v in curl(key).items())+y[b'']-m[key]['eta2'])<1e-10
        with compiled('symmetric.c') as api:
            result=dict(anchor=low(api,key),symmetric=project(api,key,range(2,8)))
        print(json.dumps(result,indent=1))
        path=here/'ad.json'
        if path.exists():
            for k,r in json.loads(path.read_bytes()).items():
                for name,v in r.items():
                    if isinstance(v,(list,float,int)):
                        np.testing.assert_allclose(result[k][name],v,rtol=1e-8,atol=1e-10)
