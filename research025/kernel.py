from fractions import Fraction as Q
for j in range(101):
 t=Q(j,200)
 cut=t-t*t
 grid=[Q(0),cut,t,Q(1,2)]
 def err(s):
  avg=(max(0,s-t)+max(0,1-s-t))/2
  return avg-(1-t)**2/2
 e=[err(s) for s in grid]
 assert max(map(abs,e))<=Q(1,8)
 assert sum((a+b)*(v-u) for a,b,u,v in zip(e,e[1:],grid,grid[1:]))==0
 val=sum((abs(a)+abs(b))*(v-u) for a,b,u,v in zip(e,e[1:],grid,grid[1:]))
 assert val==cut**2<=Q(1,16)
assert val==Q(1,16) and max(map(abs,e))==Q(1,8)
print('101 rational hinges; sharp average',val,'pointwise',max(map(abs,e)))
