from pathlib import Path
here=Path(__file__).resolve().parent
exec((here.parent/'research157/cert.py').read_text().split("a=R('.35')")[0])
def run(T,a0,a1):
 # affine alpha from a0 to a1. local time fraction x
 A=(a0+a1)/2
 A2=(a0*a0+a0*a1+a1*a1)/3
 G=A-a0/2-(a1-a0)/3
 G2=a0*a0/3+a0*(a1-a0)/4+(a1-a0)**2/20
 d=exp(R('3')*T)
 z=2*T*cut*d*A
 assert z<R('.20')
 B=sqrt(6)/2*(sqrt(sqrt(L))+sqrt(sqrt(123))*z)**2+R('.04')*9*sqrt(6)*(sqrt(380)+9*z)
 # U>5200 use factor for D, drive tail pays all modes
 err=sqrt(6)/2*(1+sqrt(sqrt(123))*z/sqrt(sqrt(L)))**2*sqrt(ut)+R('.04')*9*sqrt(11)*(1+9*z/sqrt(380))*sqrt(at)
 e=sqrt(A2)*bad+T*cut*d*sqrt(G2)*err
 b=T*d*B
 # cross 2 b G sqrt(r/3 V W) <= b G sqrt(r/3)(V+W)
 q=1-2*A*r+b*G*sqrt(r/3)
 w=r*A2+b*b*r*G2+b*G*sqrt(r/3)
 assert q>0
 t=875*q/(q+w)
 C=energy(t,260)
 v=(sqrt((q+w)*C)+e)**2
 kl=(R('.016')-T)*R('.026087')/R('.016')+T*v
 print(*[float(u.mid) for u in (T,a0,a1,B,e,t,v)],kl)
 return kl
for t,a,b in [(4,37,37),(6,31,31),(8,15,46),(9,5,54),(10,0,56),(12,0,48)]:
 run(R(t)/1000,R(a)/100,R(b)/100)
assert run(R('.009'),R('.05'),R('.54'))<R('.024107')
