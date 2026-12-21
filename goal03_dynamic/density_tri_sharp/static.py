"""At the current endpoint, the real signed polynomial has a small mixed moment."""
from edge import *
sys.path.insert(0,str(folder.parent/'density_phase_variance'))
from scalar import m,move,neutral
sys.path.insert(0,str(folder.parent/'density_lag_motion'))
import grad
v=(F(1),F('.84'),F('-.61'))
def estimate():
    z=Counter()
    for i,p in enumerate(axes):
        j,k=(i+1)%3,(i+2)%3
        x=move(move(m.defect(p,1),axes[j]),axes[k])
        for H,w in x.items():
            z[H]+=w*v[i]/2
            z[tuple(sorted(m.neg(t)for t in H))]+=w*v[i]/2
    s2,s4=neutral(z)
    a=grad.bins({k:t for k,t in z.items()if k})
    a[0]=[{0:z[()]**2}]
    ranks=grad.graph(a)
    chart=[root(d)for d in ranks]
    for _ in range(2):chart=grad.transfer(a,chart)
    s8=sum(d*d for d in chart)
    upper4=grad.charge(s4,s8)
    return dict(size=len(z),L2=out(root(grad.charge(s2,s4))),L4=out(root(upper4,4)),
        gamma2=out(s2),gamma4=out(s4),gamma4b=out(sum(ranks)),gamma8=out(s8))
if __name__=='__main__':
    row=estimate()
    print(row)
    f=folder/'static.json'
    if '--write'in sys.argv:
        with f.open('x')as fp:json.dump(row,fp,indent=1);fp.write('\n')
    else:assert row==json.loads(f.read_bytes())
