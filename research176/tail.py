from pathlib import Path
root=Path(__file__).resolve().parents[1]
exec((root/'research162/cert.py').read_text().split('a,b=')[0])
z=R('3.98')
assert 506*(1-cdf(-z))**393216<R('.002')
total=R(0)
for a,b,h in [(226,260,50),(260,320,50),(320,400,95),(400,5042,140)]:
 t=cdf(-z-R(h)/100)
 total+=R(b-a)*t/1000
 print(a,b,t,total)
rows=[line.split() for line in Path(__file__).with_name('radii.csv').read_text().splitlines()]
assert rows[0][0]=='0.226'
assert rows[0][1]=='0.570'
total=R(0)
for (a,h),(b,_) in zip(rows,rows[1:]+[('5.042','0')]):
 assert a=='0.226' or int(a.replace('.',''))%10==0
 assert R(h)>0 and R(b)>R(a)
 total+=(R(b)-R(a))*cdf(-z-R(h))
print('grid',total)

