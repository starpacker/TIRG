from pathlib import Path
here=Path(__file__).resolve().parent
src=(here.parent/'research111/run.py').read_text()
src=src.replace("here.parent/'research110","here.parent/'research110")
exec(src.split('out=[]')[0])
def orbit(x,c):
 z=x.copy()
 z[:,mask]*=c
 return z
def passive(x,ext):
 log=-mix_front(x)[2][0]
 for t,y in ext:
  if t:
   b,F,H=mix_front(x)
   c,G,J=mix_front(y)
   e=y-x-d*b
   back=x-y-d*c
   log+=min(-dot(e,e)[0]/(4*d),H[0]-J[0]-dot(back,back)[0]/(4*d))
   x=y
  else:log+=radial(x,0,y)
 return log
k1,k2,_=np.where(mask)
phases=np.stack([a*(1j)**(j*np.where(k2>7,k2-14,k2)) for a in [1,-1] for j in range(4)])
assert np.all(phases[:,k1==1]==phases[:,k1==13][:,[0,2,1]].conj())
def evaluate(a,ext,read,idx,flip):
 result=[]
 for c in phases:
  x=orbit(a,c)
  edges=[(t,orbit(y,c)) for t,y in ext]
  s=passive(x,edges)
  f=density(x,edges[:64],read*c)[0]
  endpoint,back=reverse(x,edges)
  b=density(endpoint,back[:64],read[::-1]*c)[0]
  result.append([s,b,f] if flip else [s,f,b])
 data=np.array(result)
 assert abs((data[0,1]-data[0,2])-np.loadtxt(here.parent/'research111/table.txt')[idx,6])<1e-9
 np.savetxt(here/f'film{idx}.txt',data)
 print(idx,data[:,0].ptp() if hasattr(data[:,0],'ptp') else np.ptp(data[:,0]),flush=True)
 rows.clear()
source111=(here.parent/'research111/run.py').read_text()
src=source111
body=src[src.index('for batch,'):src.index('  loga,b,back')]+src[src.index('  endpoint,_=reverse'):src.index('  final,rv=')]+'''  evaluate(a,ext,read,idx,flip[i])
'''
exec(body)
