from mpmath import iv
iv.dps=38
R=iv.mpf
sq=iv.sqrt
p=R('.246');d=R('.00228');A=R('.146');B=R('.149');X=R('4.79')
assert X**4>525
# trap raw mean
for i in range(300):
 r=R([i/100,(i+1)/100])
 assert 6*d*(r*r+p)+6*d*d*r+2*d**3 < (R('.369')*2*B-3*d)/15*(r**3+3*r*p)+R('.369')*24*R('.0005')*R('12.99')*B
assert 6*d*(1+p/9)+2*d*d+2*d**3/9 < (R('.369')*2*B-3*d)/5
der=(12*d*X/(3*p*p)**R('.25')+6*d*d*X/sq(3*p*p)+9*d+6*d*d/sq(3*p)+d**3/sq(3*p*p))/(6*B)
assert der<R('.27')
for i in range(4790):
 x=R(i)/1000
 y=R(i+1)/1000
 # residual paid from 82P and two third moment terms
 upper=d*(y+125*(y*y/2+B*y+B*B/2))
 lower=(sq(R('.002'))*82*B+x**3*(A+B)/6)*sq(1+x**4/4)
 assert upper<R('.369')*lower
assert R('.369')/R('1.369')<R('.27')
a=R(0);z=0
for j in range(64):
 a=a+R('.001')*(R('2.28')-R('2.68')*a)
 z+=R('.27')+R('.73')*a/A
print('ratio',z/64,(z/64)**(R(31)/32))


assert (z/64)**(R(31)/32)<R('.630')
assert 2*iv.exp(R('.001')*R('15.168')**2)*(z/64*R('.2399'))**R('.8')<R('.550')
