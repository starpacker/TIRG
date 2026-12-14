from pathlib import Path
here=Path(__file__).resolve().parent
text145=(here.parent/'research145/test.py').read_text()
exec(text145.split('suffix=')[0])
here=Path(__file__).resolve().parent
exec(code144[code144.index('def inspect'):code144.index('data=[]')].replace(' l=seam(x,e[64:])','').replace('np.array([seam(q[None],e[64:])-l for q in u])','continuation(x,u,e[64:])'))
src=here.parent/'research143'
for idx in range(8):
 dfile=np.load(src/f'path{idx}.npz')
 a=dfile['x'];e=list(zip(dfile['flags'],dfile['items'][:,None]));y=dfile['read']
 flip=np.loadtxt(src/f'axis{idx}.txt')[1]
 grid=np.loadtxt(src/f'grid{idx}_12.txt')
 result=[]
 for t,l,R0,oldp,oldq in grid:
  x,ed=shiftall(a,e,t)
  p=inspect(x,ed,y)
  xx,ee=reverse(x,ed)
  q=inspect(xx,ee,y[::-1])
  if flip:p,q=q,p
  assert max(abs(p[0]-oldp),abs(q[0]-oldq))<1e-10
  result.append([t,l,R0,p[1],q[1],*p[2:],*q[2:]])
  rows.clear()
 np.savetxt(here/f'grid{idx}.txt',result)
 print(idx,flush=True)
