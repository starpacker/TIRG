"""Deterministic four-edge rate check for actual v2 adaptive vision-cone.
No physical trajectories or test data."""
import math,json
def F(x,y):return math.log1p(math.exp(-x+y))-math.log1p(math.exp(x+y))
def rate(s,i,K,lam):
    own=s[i]; other=s[1-i]; n=3+other; d=(1 if i==0 else -1)*(other-1)
    x=2*(K+lam/2)*n;y=lam*d
    return 1/(1+math.exp(own*x+y))
cycle=[(1,1),(-1,1),(-1,-1),(1,-1),(1,1)]
rows=[]
for K in [0,.1,1/2.53513,1]:
    lam=.1;q=1/(1+math.exp(8*K+4*lam))
    A=sum(math.log(rate(cycle[j],j%2,K,lam)/rate(cycle[j+1],j%2,K,lam)) for j in range(4))
    exact=F(4*(K+lam/2),2*lam)-F(4*(K+lam/2),-2*lam)
    reciprocal=sum(math.log(rate(cycle[j],j%2,K,0)/rate(cycle[j+1],j%2,K,0)) for j in range(4))
    assert abs(A-exact)<1e-12 and A<-.0396 and abs(reciprocal)<1e-12
    rows.append(dict(K=K,lambda_=lam,q=q,A=A,closed_form_A=exact,local_lower=A*A*q**20/64,reciprocal_affinity=reciprocal))
print(json.dumps(rows,indent=2))
