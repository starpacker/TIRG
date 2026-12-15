"""Check sorted shell pricing against direct ordered momenta."""
from shell import *
import projection as alt
q0=2.974
for w in [np.ones(9),np.eye(9)[2]/12,np.arange(9)*.1]:
 l,d=propose(w)
 x,y=float(l),float(d)
 C=1+k*(float(c)-float(h)/y)
 C[0]=1-float(h)*y
 a=x*C-w
 R=alt.k+q0
 full_weight=np.array([a[shell.index(int(i))] for i in alt.k])
 s1,_=alt.costs(.824,q0,full_weight)
 high=float(x*x*s1[2:,1].sum()/4)
 ordered=high+x*float(E)+z@w+(x*float(e0)+2*w[0]*float(b))**2/(4*a[0])+sum((x*float(e1)+2*w)**2*variance/(4*a))
 ref=float(calc_exact([F(t) for t in w],l,d))
 print('ordered, rational, difference',ordered,ref,abs(ordered-ref))
 assert abs(ordered-ref)<1e-10
# One-dimensional dissipative Gaussian model at the exact optimal coupling.
# Target rate a and reference q. Displacement W=(sqrt(q/a)-1)Z.
for alpha in (1,2,3,6):
 q=F(3)
 gamma=(float(q)/alpha)**.5
 work=(gamma-1)*(float(q)-alpha*gamma)/float(q)
 assert work>=0 and abs(work-(gamma-1)**2/gamma)<1e-12
print('Gaussian work check passed')
