from pathlib import Path
exec(Path(__file__).with_name('gate.py').read_text().split('code=src')[0])
x=X[:8]
G=q*x+ft(inv(x)**3/6)
Y=x-h*G
F=ft((inv(1j*ks*x[:,None])**2).sum(1))
def value(y):
 D=inv(1j*ks*y[:,None])
 m=inv(y)
 fb=ft((D**2).sum(1))
 fb[:,0,0,0]+=2*h*((q-1)*n).sum()
 L=(x-y)+h*((q+.123)*y+ft(m**3/6))
 U=avg((D*inv(conv*ft(m*m+.246)[:,None])).sum(1))
 return .01*(avg(inv(fb)*inv(L))+h*(U+j0*avg(m))-avg(inv(F)*inv(y-Y)))
for v in [X[10:18],F/100,G/60]:
 e=1e-5
 err=(value(Y+s*e*v)-value(Y-s*e*v))/(2*e)-(grad(x,Y,F)*real(v)).sum(1)
 print(abs(err).max())
 assert abs(err).max()<1e-9
