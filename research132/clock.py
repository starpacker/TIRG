from integral import *
def pick(t):
 if t<.34:return round(t*142)*10
 if t>.7:return 0
 return round((557+980*(t-.40)+max(0,t-.5)*160)/10)*10
def ub(x):
 return int(float(x.b)*1e13)+2
with open(here/'clock.csv','w') as file:
 for a,f,front,total in table(pick):
  row=[round(1000*float(a.mid)),ub(f),ub(front),ub(total)]
  for u,v in zip(row[1:],(f,front,total)):assert R(u)/10**13>v
  print(*row,sep=',',file=file,flush=True)

