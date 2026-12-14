from pathlib import Path
root=Path(__file__).resolve().parents[1]
s=(root/'research212/mom.py').read_text().split('script=s;exec(script);s=script')
exec(s[0]+'\n'+s[1][s[1].index('s=s.replace'): ])
tab=[tuple(map(int,line.split())) for line in (root/'research233/cdf.txt').read_text().splitlines()]
s=s.replace(' Y=up(Y+12*min(cost(M,sd),cost(oldM,old)))','''
 raw=up((1+eps)*((1-u)*sqrt(F('2.078e-8'))+u*sqrt(var))) if j else sd
 rem=(1+1/eps)*F(1,10**7)*(a**3/F('.12'))**2
 def cross(i,n):
  k=(1+eps)*F(i,10**6)+rem
  h=F(n,10**16)*(1+eps)**2
  return k*X+sqrt(Y*(raw**2+max(0,max(0,M-k)**2-h)))+M*M+raw**2
 Y=up(Y+12*min(cost(M,sd),cost(oldM,old),min(cross(i,n) for i,n in tab)))''')
exec(s)

assert Y<F('.013630') and X<F('.052368')
