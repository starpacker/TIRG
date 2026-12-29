import sympy as s
from itertools import combinations
from functools import reduce
from operator import mul
prod=lambda t:reduce(mul,t,s.Integer(1))
x=s.symbols('x0:4');y=s.symbols('y0:4');G0,Gh=s.symbols('G0 Gh')
m=[(x[i]+y[i])/2 for i in range(4)];d=[y[i]-x[i]for i in range(4)]
P0=prod(x);Ph=prod(y);PM=prod(m);Pbar=(P0+Ph)/2
Gbar=(G0+Gh)/2;dg=Gh-G0
L=[d[i]*prod(m[k]for k in range(4)if k!=i)for i in range(4)]
tri={I:prod(d[k]for k in I)*m[next(j for j in range(4)if j not in I)]for I in combinations(range(4),3)}
C=[sum(v for I,v in tri.items()if i in I)for i in range(4)]
R=[sum(d[i]*d[j]*prod(m[k]for k in range(4)if k not in (i,j))for j in range(4)if j!=i)for i in range(4)]
Q4=prod(d);AVF=[L[i]+C[i]/12 for i in range(4)]
assert s.expand(sum(AVF)-(Ph-P0))==0
for i in range(4):
 A=y[i]*prod(x[j]for j in range(4)if j!=i);B=x[i]*prod(y[j]for j in range(4)if j!=i)
 W=G0*A-Gh*B
 right=2*Gbar*AVF[i]+Gbar*C[i]/3+dg*(R[i]/2+Q4/8)-(Gh*Ph-G0*P0)
 assert s.expand(W-right)==0
# asymmetric polynomial discrete-gradient, assigning all triple contact which includes c=1 to c
c=1
S=[L[i]+sum(v/4 if i==c and c in I else v/12 if c not in I and i in I else 0 for I,v in tri.items())for i in range(4)]
assert s.expand(sum(S)-(Ph-P0))==0
assert s.expand(S[c]-(AVF[c]+C[c]/6))==0
# Treat gate factors as independent endpoint values, exact coordinate-local product discrete gradient.
a=s.symbols('a0:3');b=s.symbols('b0:3');gm=[(a[i]+b[i])/2 for i in range(3)];gd=[b[i]-a[i]for i in range(3)]
B=[gd[i]*(prod(gm[j]for j in range(3)if j!=i)+prod(gd[j]for j in range(3)if j!=i)/12)for i in range(3)]
assert s.expand(sum(B)-prod(b)+prod(a))==0
print('PASS all 4 exact leg identities; AVF and c-anchored quartic discrete gradients; exact separable gate completion')
