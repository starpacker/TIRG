from pathlib import Path
exec(Path(__file__).with_name('tail.py').read_text().split('for j in [1,')[0])
for j in [1,2,3,4,5,6,8]:
 z=j/2
 best=R(1)
 for i in range(12,23):
  pts=[0,round(i*.01-.045,3),round(i*.01+.045,3),.31,.45]
  p=bound(z,pts)
  if p<best:best=p;opt=pts
 print(z,opt,best)
