from mpmath import iv
iv.dps=36
R=iv.mpf
sq=iv.sqrt
p=R('.246');d=R('.00228');A=R('.146');B=R('.149');X=R('4.79')
# .98^2 (x+B)^2 <= (x+B/2)^2+p
u=R('.98')**2
assert (B*(1-2*u))**2<4*(1-u)*(p+B*B*(R('.25')-u))
assert R('.001')*(125+15*X**2/6+R('15.168'))<R('.198')
for i in range(4790):
 x=R(i)/1000
 y=R(i+1)/1000
 lower=(sq(R('.002'))*82*B+x**3*(A+B)/6)*sq(1+x**4/4)
 for q in (0,125*(y+B)**2):
  assert d*(y+q/2)<R('.174')*(lower+sq(R('.002'))*B*R('.98')*q/(y+B))
assert 8*R("1.03")**4>9
def ratio(X):return (12*d*X*R("1.03")/sq(3*p)+6*d*d*X/sq(3*p*p)+9*d+6*d*d/sq(3*p)+d**3/sq(3*p*p))/(6*B)
der=ratio(X)
print(der)
assert der*R("1.27")<R(".27")
for i in range(2300):
 r=R([i/1000,(i+1)/1000])
 assert 6*d*(r*r+p)+6*d*d*r+2*d**3 < (R('.27')*2*B-3*d)/15*(r**3+3*r*p)+R('.27')*24*R('.0005')*R('12.99')*B+R('.0029')*r*r
extra=R('.0029')*15*R('.198')**2+3*d*d*(R('.198')**2+p)+d**3*R('.198')
credit=(R('.27')-R('1.27')*ratio(R(3)))*sq(R('.002'))*6*B*sq(3*p*p)+(R('.27')-R('.174'))*24*R('.0005')*sq(R('.002'))*82*B
print(extra,credit)
assert extra<credit
assert extra<(R('.27')-R('.174'))*24*R('.0005')*sq(R('.002'))*82*B*sq(1+R(81)/4)
a=R(0);z=0
for j in range(64):
 a+=R('.001')*(R('2.28')-R('2.68')*a)
 z+=R('.213')+R('.787')*a/A
z/=64
assert R('.27')/R('1.27')<R('.213')
print(z**(R(31)/32),2*iv.exp(R('.001')*R('15.168')**2)*(z*R('.2399'))**R('.8'))

