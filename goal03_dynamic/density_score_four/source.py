"""F, ∇F, H^{-1/2}F and H^{-1}F Gaussian energies for Bochner diagnostics."""
from pathlib import Path
import sys
dest=Path(__file__).resolve().parent
sys.path.insert(0,str(dest.parent/'density_hodge_second'))
from forms import *
def energy():
    E=Counter()
    for W,size in reps():
        n=len(W)
        p,A,Lam=slots(W)
        den=prod(fac(i) for i in Counter(W).values())*prod(hd.q[z] for z in W)
        m=size*fac(n-1)**2*Lam**2*p**2/den
        for j in [0,1,-1,-2]:E[j,n]+=Lam**j*m
    Z={}
    for j in [0,1,-1,-2]:
        rows=[E[j,d]for d in range(1,6)]
        Z[str(j)]=dict(by=[fmt(x)for x in rows],total=fmt(sum(rows)))
    assert Z['-1']['total']==read('density_hodge_second/checked')['P']['gaussian2']
    return Z
if __name__=='__main__':
    data=energy()
    p=dest/'checked.json'
    print(json.dumps(data,indent=1))
    if '--store'in sys.argv:
        with p.open('x')as f:json.dump(data,f,indent=1);f.write('\n')
    else:assert json.loads(p.read_bytes())==data
