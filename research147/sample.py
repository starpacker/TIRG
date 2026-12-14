from pathlib import Path
here=Path(__file__).resolve().parent
data146=(here.parent/'research146/run.py').read_text()
exec(data146.split('for idx in range')[0])
here=Path(__file__).resolve().parent
switch=[]
segment=code111[code111.index('def bridge'):code111.index('def density')]
segment=segment.replace('   log+=np.minimum(0,H-J+(dot(u,u)-dot(back,back))/(4*d))','   rawA=H-J+(dot(u,u)-dot(back,back))/(4*d)\n   switch.append(rawA)\n   log+=np.minimum(0,rawA)')
exec(segment)
suffix147=text145[text145.index('def continuation'):text145.index('suffix=')]
exec(suffix147.replace('  h=np.minimum','  switch.append(H-J+(dot(noise,noise)-dot(rev,rev))/(4*d))\n  h=np.minimum'))
def parts(a,e,y):
 switch.clear()
 z,steps,r=bridge(a,e[:64],y,0.,[g,-g])
 x=reverse(a,e[:64])[0]
 u=reverse(z,steps)[0]
 l=r+continuation(x,u,e[64:])
 M=np.array(switch)
 assert len(M)==sum(int(t) for t,v in e)
 return l,M
for i in range(8):
 dfile=np.load(src/f'path{i}.npz')
 a=dfile['x'];e=list(zip(dfile['flags'],dfile['items'][:,None]));y=dfile['read']
 flip=int(np.loadtxt(src/f'axis{i}.txt')[1])
 grid=np.loadtxt(src/f'grid{i}_12.txt')
 ans=[]
 for t,l,R0,oldp,oldq in grid:
  x,ed=shiftall(a,e,t)
  p=parts(x,ed,y)
  xx,ee=reverse(x,ed)
  q=parts(xx,ee,y[::-1])
  if flip:p,q=q,p
  assert np.max(abs(p[1][:,0]+q[1][::-1,0]))<1e-9
  fields=[]
  for r,M in [p,q]:
   penalty=np.minimum(0,M).sum(0)
   fields.extend([np.r_[R0+r-penalty[1:],M[:,1:].ravel()]])
  ans.append(fields)
  rows.clear()
 np.save(here/f'piece{i}.npy',ans)
 print(i,flush=True)
