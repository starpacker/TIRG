from pathlib import Path
root=Path(__file__).resolve().parents[1]
values=[tuple(map(int,line.split())) for line in (root/'research234/static.txt').read_text().splitlines()]
s0=(root/'research233/mom.py').read_text().split('exec(s)')[0]
exec(s0.replace("root/'research233/cdf.txt'","root/'research233/cdf.txt'"))
s=s.replace(' Y=up(Y+12*min(cost', '''
 if not j:H2=0
 def phi(J):
  t=F(J,5)
  return min(F(320+20*i-10*J,10**6)*X+sqrt(Y*(F(n,10**14)+t*lam*F(1,10**7)*H2)) for jj,i,lam,n in values if jj==J)
 J=int(5*u)
 beta=5*u-J
 new=(1+eps)*((1-beta)*phi(J)+beta*phi(J+1))+rem*X+M*M+raw**2
 Y=up(Y+12*min(new,cost''')
exec(s)
assert Y<F('.013335') and X<F('.052368')
