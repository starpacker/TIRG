"""Fresh joint price using the same previously frozen ten-node quadrature."""
from prepare import *
from math import sqrt
def read(k):return j.read(k+'.json')
N=float(read('density_current_delta/account2')['N'])
sig=float(read('density_current_delta/account2')['sigma'])
G2=float(read('hodge_force/checked')['i_(D-U) H']['total_energy_upper'])
var=float(read('density_multiplier_t/inputs')['variance'])
dims=np.array([6,24,12])
K=np.array([9,45,18])
xi=4*K/(j.m+K)**2
g=np.array([float(y['2'])for y in j.field])
def account(L,N=N,sig=sig):
    A,T,G=np.asarray(L)
    dual=sum(A*A/dims/xi)
    tau=sqrt(G2+sig*sqrt(var))
    fee=[sqrt(N*dual),.5*tau*sqrt(sum((A*A+sig*T*T)/dims)),
         .5*(sum(A*g)+sig*sum(G))]
    return dict(unit=L.tolist(),dual=dual,cost=fee,total=sum(fee))
def cached(space):
    with (space/'staticmark_Q').open('rb')as f:
        n=3*9*8*8*10
        for tag,H in groups(space).items():
            for key,G in H:
                B=np.frombuffer(f.read(n*8),'<f8').reshape(3,9,8,8,10)
                yield key,B
        assert not f.read(1)
def save(name,d):
    p=here0/(name+'.json')
    if '--store'in sys.argv:
        with p.open('x',encoding='ascii')as f:json.dump(d,f,indent=1);f.write('\n')
    else:
        def near(a,b):
            if isinstance(a,dict):
                assert set(a)==set(b)
                for k,v in a.items():near(v,b[k])
            elif isinstance(a,list):assert np.allclose(a,b,rtol=1e-8,atol=1e-11)
            elif isinstance(a,(int,float)):assert abs(a-b)<=1e-8*(1+abs(b))
            else:assert a==b
        near(d,json.loads(p.read_bytes()))
if __name__=='__main__':
    a={k:account(np.asarray(t['units']))for k,t in read('density_mark/joint10').items()}
    print(a['all'])
    save('base',a)
