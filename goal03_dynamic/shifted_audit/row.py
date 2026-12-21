"""Centred Fisher direction paid only on the gradient of U."""
from pathlib import Path
import json,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]))
from goal03_dynamic.jac_cost.check import F,N,K,z,delta,comb,field,square,projected,rt,out
assert __debug__
def row(k):
    n=sum(K(i)==k for i in N)
    a={i:F(1,n) for i in N if K(i)==k}
    h=abs(z-F(k,25))
    y=[a.get(i,0) for i in N]
    sq=projected(a)
    ans=[]
    for j in range(5):
        total=F()
        for l in range(j+1):
            p=2*(j-l)
            g=field(p+2,l,y)+2*h*field(p+1,l,y)+h**2*field(p,l,y)
            s=square(p,l,sq)
            total+=comb(j,l)*delta**l*(rt(g)+rt(s)/2)**2
        ans.append(total)
    return ans

def run():
    full=json.loads((here.parent/'jac_cost/checked.json').read_bytes())['upper']
    result={}
    for k in (9,18,45):
        a=[min(x,F(y)) for x,y in zip(row(k),full[str(k)],strict=True)]
        b=[(1-delta)*x+delta*F(y) for x,y in zip(a,full[str(k)],strict=True)]
        result[k]=dict(zero=list(map(out,a)),direction=list(map(out,b)))
    return result
if __name__=='__main__':print(json.dumps(run(),indent=1))
