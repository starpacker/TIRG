"""Price the combined static and one-interval OU endpoint in 10^6/(2K) units."""
from pathlib import Path
import sys
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_phase_current'))
import bounds as b
from bounds import bl,F,gzip,json,np,sq
def read(x):return json.loads((home.parent/(x+'.json')).read_bytes())
def calc():
    z=json.loads(gzip.decompress((home/'grids.json.gz').read_bytes()))
    low=read('density_phase_lag/low')
    assert z['x_sha256']==low['solution_sha256'] and z['grid']==b.G
    h=b.high(z)
    assert h['norm']<3
    # Increase the entire defect allowance by a factor of 2 for x and extra known input.
    h['negative_error']*=2
    a,m,w=b.joint(z,h)
    energy=sq(F(bl.read('density_outer/combined')['normalization']['energy']))
    terms=low['raw_terms']
    assert terms<=2400000
    # Every orbital basis norm <= 3 through rank 8. Cauchy with ||r||_2 < 2.
    error=terms*F(5,10**12)*3*2
    short=energy*(F(low['negative'])+h['negative_error'])+error
    limits=[];prices={}
    for side,spec in [(-1,[-495,-88,-96,86,-291]),(1,[-479,-92,-90,81,291])]:
        q=np.array([F(1)]+[F(v,1000)for v in spec],dtype=object)
        d=q@a@q
        t=abs(q[-1])
        cross=2*t*h['cross_error']*(abs(1+q[3])+abs(q[2]))
        inv=(sq(q@m@q)+abs(q)@w)**2
        fee=(d+cross+inv)/(4*bl.k*t)
        val=F(low['center'][int(side>0)])+side*(fee+short)
        limits.append(val)
        prices[str(side)]=dict(parameters=spec,direct=bl.upward(d),inverse=bl.upward(inv),cross=bl.upward(cross),fee=bl.upward(fee))
    def pair(x):return [bl.downward(x[0]),bl.upward(x[1])]
    rev=read('density_phase_reverse/checked')
    d=F(rev['price_micro'])
    k=list(map(F,read('density_phase_time/checked')['c']['K']))
    d=max(d,F(rev['total'])*500000/k[0])
    p,q=limits[0]-d,limits[1]+d
    lag=[2*p*k[0 if p>0 else 1]/10**6,2*q*k[1]/10**6]
    return dict(conditional=True,center=low['center'],input=bl.upward(error),short=bl.upward(short),
        high={k:bl.upward(x)for k,x in h.items()},costs=prices,static=pair(limits),
        remainder=bl.upward(d),full=pair([p,q]),H=pair(lag),gate_D=False,reopen=False)
if __name__=='__main__':
    obj=calc()
    if (home/'checked.json').exists():assert json.loads((home/'checked.json').read_bytes())==obj
    print(json.dumps(obj,indent=1))
