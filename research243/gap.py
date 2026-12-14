from fractions import Fraction as Q
d=Q('.1')
G=lambda x:x+x**3/6
def A(m):
 x=m-d/2
 y=x+d
 return d**3*(x+y)/24+(G(x)**2-G(y)**2)/4000
for s,sign in [(-2,1),(-Q('.1'),-1),(Q('.1'),1),(2,-1)]:
 print(s,A(s))
 assert sign*A(s)>0
