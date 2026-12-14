from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research305/check.py').read_text().split('for n in range')[0])
table.update({int(x.split()[0]):R(x.split(',')[1].split(']')[0]) for x in (root/'research306/table.txt').read_text(encoding='utf-16').splitlines() if '[' in x})
assert list(table)[-111:]==list(range(30,141))
L=R(8)
m=1/R(46)+R('.000224')
b=R('2.2')
hit=iv.exp(L)*iv.sqrt(table[80])
clip=iv.exp(L)*2*iv.sqrt(2)*m*iv.exp(-b/(2*m))
print('hit,clip',hit.b,clip.b)
for n in range(14,33,2):
 lo=R(0);r=R(1);u=v=R(0)
 for i in table:
  hi=R(i)/10
  if i<=80:u+=norm(r)*tail(n,lo,hi)
  else:v+=norm(r)*iv.sqrt(sum(((2*hi)**j-(2*lo)**j)/math.factorial(j) for j in range(2,n+1,2)))
  lo=hi;r=table[i]
 y=R('1.1')
 g=y**(n//2-32)
 r=R('7.62e-50')
 c=iv.log(4096/r)/6
 w=iv.sqrt(sum((28*y)**j/math.factorial(j) for j in range(2,n+1,2)))*iv.sqrt(2*r)/46*((c+R(1)/3)/(1-g)+64*iv.log(y)/6*g/(1-g)**2)
 print(n,*[float(z.b) for z in [u,v,w]],(u+v+w+clip+2*b*hit).b)
