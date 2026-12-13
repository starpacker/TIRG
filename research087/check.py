from mpmath import iv
iv.dps=40
R=iv.mpf
b=R(['-.164444','-.164443'])
f=lambda x:1+6*x+3*x**3
assert f(b.a)<0 and f(b.b)>0
t=1+b*b
det=t*(t+b)-(1+2*b)**2/2
assert det>0
C=(36+108*b)**2*t/det
D=(36+108*b)*9*(-1+6*b)/2
H=(R('1.5')+2*b+6*b*b+R('1.5')*b**4)/6
print(b,C,D,H,H*C+D)
assert H*C+D< -48
