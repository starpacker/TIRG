from mpmath import iv
iv.dps=32
R=iv.mpf
q=R('.25')
D=iv.log((1+q)/(1-q))+2*q/(1-q*q)
e=q*D+2*q*q/(1-q*q)
# F-g F'=-2g^2/(1-g^2)
K=D/q+2*q/(1-q*q)
print('K',K,'sup',K*q)
for a in ('1e-4','1e-5','1e-6'):
 for r in ('1e-6','1e-7','1e-8'):
  u=R(a);v=R(r)
  err=2*K*u*v+K*q*v*v
  print(a,r,float(err.b),float((2*err+R('75.411')*4*v*v+R('1.333e-14')).b))
