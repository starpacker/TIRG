"""Exact interface and conditional budget checks. No sampling."""
from shift import *
from math import ceil,isqrt
def rootup(x):
    d=10**30
    t=isqrt(int(x*d*d))
    assert x>=0
    return F(t+(t*t<x*d*d),d)
def show(x):
    n=ceil(x*10**20)
    return "%d.%020d"%(n//10**20,n%10**20)
def data(f):
    return json.loads((here/f).read_bytes())
def run():
    assert list(w[t]for t in cam()[:3])==[(1,0,0),(1,1,0),(1,2,0)]
    assert all(flip(j)==k for j,k in zip(cam()[:3],cam()[3:]))
    cap=[0]*4;count=0
    for h,z,I,co in rows():
        n=z+len(I)
        mult=math.factorial(n)//math.prod(math.factorial(u)for u in Counter(I+(0,)*z).values())
        cap[n]=max(cap[n],max(map(abs,co))/mult)
        count+=1
    assert cap[1]<3 and cap[2]<2 and cap[3]<F('.17')
    assert count==3115 and len(grams()[0])==1645
    assert third()==[.0133764,.0133764,.0133452]
    ref=data('single.json');p=F(ref['p']);q4=F(ref['q'])
    delta=F(ref['delta'])
    # displayed p, q and delta have each been rounded upward
    assert delta>=2*(p-F(1,10**25))+q4 and delta<F('.08')
    assert q4==F(data('../density_fisher_p/checked.json')['norm']['Q4'])
    a=data('../density_static_lift/checked.json')['A']
    d=F(a['Z']);c=F(a['nonJ_rms'])
    x=rootup(F('.008')*rootup(F('.26')))*(rootup(rootup(F('.43')))+delta)
    raw=(c+d/2)**2+x*x/2+F(4,3)*x*d+d*d
    joint=c*c+d*d+x*x/2+d*rootup(c*c+(4*x/3)**2)
    assert joint<raw<F('.0026')
    print('Only if M^2<=.26 and N_new^2<=.43. x, separate, joint',*(show(t)for t in (x,raw,joint)))
if __name__=='__main__':
    assert __debug__
    run()
