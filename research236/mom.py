from pathlib import Path
root=Path(__file__).resolve().parents[1]
tab2=[tuple(map(int,line.split())) for line in (root/'research236/static.txt').read_text().splitlines()]
s1=(root/'research234/mom.py').read_text().rsplit('exec(s)',1)[0]
exec(s1)
s=s.replace(' Y=up(Y+12*min(new,cost','''
 J=int(10*u)
 beta=10*u-J
 def dual(i):
  t=F(i,10)
  ii,m1,m2=tab2[i]
  assert ii==i
  e=t*(H2+F(1,4096))
  return F(m1,10**12)+F('.0004')*e,F(350-5*i,10**6)*X+sqrt(Y*(F(m2,10**15)+F('2e-7')*e))
 aa,bb=dual(J)
 cc,dd=dual(J+1)
 MM=min(M,up((1+eps)*((1-beta)*aa+beta*cc)+rem))
 new2=(1+eps)*((1-beta)*bb+beta*dd)+rem*X+M*M+raw**2
 Y=up(Y+12*min(new2,new,cost''').replace('X=up(X+2*M)','X=up(X+2*MM)')
assert 'X=up(X+2*MM)' in s
exec(s)
