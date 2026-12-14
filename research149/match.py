from pathlib import Path
here=Path(__file__).resolve().parent
prefix=(here.parent/'research143/run.py').read_text().split('def orbitinfo')[0]
exec(prefix)
def load(i):
 a=np.load(here.parent/f'research143/path{i}.npz')
 x=a['x'];e=list(zip(a['flags'],a['items'][:,None]));y=a['read']
 if int(np.loadtxt(here.parent/f'research143/axis{i}.txt')[1]):
  x,e=reverse(x,e);y=y[::-1]
 return x,e,y
p137=(here.parent/'research137/run.py').read_text()
exec(p137[p137.index('def shift'):p137.index('def weight')].replace('def shift(a,edges,y)','def replace(a,edges,y,target)').replace('y[::-1]','target'))
Y=[load(i)[2] for i in range(8)]
ref=np.loadtxt(here.parent/'research139/table.txt')
r140=np.loadtxt(here.parent/'research140/table.txt')
def run(i):
 a,e,y=load(i)
 out=[]
 for j,t in enumerate(Y):
  for r in (0,1):
   target=t[::1-2*r]
   x,w=replace(a,e,y,target)
   val=score(x,w,target)
   if i==j and not r:assert abs(val[1]-val[2]-ref[i,6])<1e-9
   if r:val=val[[0,2,1]]
   out.append(val)
   rows.clear()
 np.savetxt(here/f'col{i}.txt',out)
 print(i,flush=True)
if __name__=='__main__':
 import sys
 for i in map(int,sys.argv[1:]):run(i)
