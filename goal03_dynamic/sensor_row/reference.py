"""One direct upper estimate for the multiplication-based pointwise comparison."""
from price import *
def run():
    var=sum(1/q(i) for i in S)
    rows={}
    for p in orders:
        # Minkowski in L^4(space) / L^(2p)(probability), stationary Gaussian in space.
        z=up(sum(comb(2*p,2*i)*b**(2*p-2*i)*var**i*prod(range(1,2*i,2)) for i in range(p+1)),2*p)
        w=min(up(123,4)*S0[2*p],S0[2*p]+up(122,4)*W[2*p])
        g=up((F(81)/(81+m))**(p//2)*prod(122+2*i for i in range(p//2)),p)+sqrtT[p]
        val=(z+w)**2/2+F('.36')*g
        rows[p]=dict(A=show(up(F('4.152'))*val),B=show(up(F('3.898'))*val))
    return rows
if __name__=='__main__':print(json.dumps(run(),indent=1))
