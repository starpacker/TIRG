"""Rational receipts. Execute from the project root without -O."""
from lift import *
assert __debug__
def interval(x):
    if isinstance(x,dict):return {k:interval(v) for k,v in x.items()}
    if isinstance(x,int):return x
    def show(j):
        s='-' if j<0 else ''
        return f'{s}{abs(j)//10**15}.{abs(j)%10**15:015d}'
    return [show(x*10**15//1),show(-((-x*10**15)//1))]
def receipt():
    z=all_terms()
    E=4*sum(block(n)[3] for n in range(1,5))
    beta=F(337,1000)
    n,cost=partial(beta)
    C=F(json.loads((here.parent/'hodge_force'/'checked.json').read_bytes())['i_(D-U) H']['total_energy_upper'])
    assert C<F(270055,10**8)
    a=F(37,50)
    r=(1-a)**2*E+2*a*(1-a)*z['cross']+a*a*(z['energy']+C)
    eta=F(74,100)
    limit=beta*r/(1-eta)**2+a*a*cost
    assert limit<F(17,10)**2
    return interval(dict(simple=witness(F()),mixed=witness(F(4,100)),full=weighted(),center=center(),
         graphs=z,h_norm2=n,h_energy=E,resolvent_cost=cost,beta=beta,rotation_upper=C,
         a=a,residual2_upper=r,eta_assumed=eta,sigma2_conditional=limit))
def main():
    out=receipt()
    path=here/'checked.json'
    if '--write' in sys.argv:
        with path.open('x',encoding='utf8',newline='\n') as f:json.dump(out,f,indent=1)
    assert out==json.loads(path.read_bytes())
    print('Exact form barriers and conditional residual verified.')
if __name__=='__main__':main()
