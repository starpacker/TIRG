"""Two exact identities for arbitrary stationary Markov dynamics; no draws."""
from itertools import product
from math import prod
from fractions import Fraction as F
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from TIRG_03_Sigma_check import weights

def multiply(*vs):
    return tuple(prod(y) for y in zip(*vs))

def tr(P):return list(zip(*P))
def apply(P,v):return tuple(sum(a*b for a,b in zip(row,v)) for row in P)
def dot(a,b):return sum(multiply(a,b))
def run(s):
    # Circulating nearest-neighbour chain, positive holding and uniform stationary law.
    n=5
    P=[[F(2*(i==j)+(4+s)*((j-i)%n==1)+(4-s)*((i-j)%n==1),10)
        for j in range(n)] for i in range(n)]
    assert all(sum(x)==1 for x in P+tr(P))
    a,d,c=(2,-3,1,0,2),(-2,3,0,1,5),(5,2,-1,1,-2)
    pi=(F(1,n),)*n
    # Direct sum over every five-frame outcome of this exact finite law.
    raw=list(weights().items())
    total=F(0)
    for movie in product(range(n),repeat=5):
        mass=F(1,n)
        for i,j in zip(movie,movie[1:]): mass*=P[i][j]
        if not mass: continue
        value=sum(w*a[movie[i]]*c[movie[j]]*d[movie[k]]*d[movie[l]]
                  for (i,j,k,l),w in raw)
        total+=mass*value
    f=(a,d,multiply(a,d),multiply(d,d))
    def diff(Q,u):
        result=[]
        for x in f:
            y=x
            for _ in range(u):y=apply(Q,y)
            result.append(tuple((z-b)/u for z,b in zip(y,x)))
        return result
    def pair(left,right):
        return sum(z*(dot(pi,multiply(x,left[i],right[j]))-dot(pi,multiply(x,left[j],right[i])))
                   for z,x,i,j in [(3,multiply(c,d),0,1),(1,c,2,1),(1,c,0,3)])
    W=[[6,-4,1],[-4,1,0],[1,0,0]]
    middle=anti=F(0)
    for u,v in product(range(1,4),repeat=2):
        forward=diff(P,u)
        backward=diff(tr(P),u)
        current=[tuple((x-y)/2 for x,y in zip(plus,minus)) for plus,minus in zip(forward,backward)]
        late=diff(P,v)
        middle-=W[u-1][v-1]*pair(backward,late)/6
        anti+=W[u-1][v-1]*pair(current,late)/3
    assert total==middle==anti
    return str(total)
if __name__=='__main__':
    assert __debug__
    ans=[run(k) for k in (-3,0,3)]
    assert F(ans[0])==-F(ans[2])!=0 and F(ans[1])==0
    print(json.dumps(dict(scope='finite identity test, unit frame spacing',readouts=ans),indent=2))
