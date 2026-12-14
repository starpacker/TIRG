from mpmath import iv
iv.dps=35
R=iv.mpf
v=1/R(12)
# x^2 <= v^2 + 4v(v+sqrt(v)*x)
p=4*v*iv.sqrt(v)
x=(p+iv.sqrt(p*p+20*v*v))/2
M=iv.sqrt(v+R('.371')*x)/46
print(v,x,M)
for a,b in [('3.791e-6','1.192e-7'),('3.529e-9','9.984e-11'),('2.73e-12','7.313e-14')]:
 print(a,b,16*M*iv.sqrt(R(a)**2+R(b)**2))
