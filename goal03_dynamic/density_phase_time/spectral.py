"""A first-cell Plancherel lower bound for every scalar signed lag filter."""
from transfer import *
from math import comb
def pair(P,Q):
    return sum(a*b/(i+j+1) for i,a in P.items()for j,b in Q.items())
def witness(a,b,N=18):
    a,b=sorted((a*h,b*h))
    assert 0<a<b<=F(2,5)
    A=Counter();B=Counter()
    for j in range(N+1):
        for P,v in ((A,a**j),(B,(b**j-a**j)/(b-a))):
            P[j+1]+=v/fac(j+1)
            P[j+2]-=F(3,2)*v/fac(j+2)
    eps=2*F(2,5)**N/fac(N)
    AA=pair(A,A)
    BB=pair(B,B)
    AB=pair(A,B)
    # Independent complete square via the polynomials integrated one degree at a time.
    A0=[a**k/fac(k)for k in range(N+1)]
    B0=[sum(b**l*a**(k-1-l)for l in range(k))/F(fac(k))for k in range(N+1)]
    def v(i,j):
        x=F(3,2*(i+2));y=F(3,2*(j+2))
        return (F(1,i+j+3)-(x+y)/(i+j+4)+x*y/(i+j+5))/((i+1)*(j+1))
    assert all(pair(P,Q)==sum(u*w*v(i,j)for i,u in enumerate(H)for j,w in enumerate(L))
        for (P,H),(Q,L) in [( (A,A0),(A,A0)),((B,B0),(B,B0)),((A,A0),(B,B0))])
    assert AA>0 and BB>0 and AB>0
    return sq(4*(AA-(AB+4*eps)**2/BB),False)
def run():
    table=json.loads((home/'checked.json').read_bytes())
    out={}
    for k,r in table.items():
        d=witness(F(r['alpha']),F(r['beta']))
        value=F(r['gamma_triangle_floor'])*h*d*10**6/r['norm']
        assert value>F(r['illustrative_J_micro'])
        out[k]=dict(multiplier_lower=fmt(d,False),J_micro_lower=fmt(value,False),
                    pilot=fmt(F(r['illustrative_J_micro'])))
    return out
if __name__=='__main__':
    val=run()
    print(json.dumps(val,indent=1))
    f=home/'spectral.json'
    if '--write'in sys.argv:
        with f.open('x',encoding='ascii')as g:json.dump(val,g,indent=2);g.write('\n')
    else:assert json.loads(f.read_bytes())==val
