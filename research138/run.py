from pathlib import Path
here=Path(__file__).resolve().parent
body137=(here.parent/'research137/run.py').read_text()
exec(body137.split('result=[]')[0])
def evaluate(a,edges,y,idx,flip):
 ref=np.loadtxt(here.parent/'research112'/f'film{idx}.txt')
 out=[]
 x,e=involution(a,edges,y)
 dc=weight(a,edges,y)-ref[0,0]
 for j,c in enumerate(phases):
  r=ref[j].copy()
  r[0]+=dc
  z=orbit(x,c)
  w=[(t,orbit(b,c)) for t,b in e]
  b=score(z,w,y*c)
  if flip:b=b[[0,2,1]]
  out.extend([r,b])
  rows.clear()
 np.savetxt(here/f'film{idx}.txt',out)
 print(idx,flush=True)
exec(body137[body137.index('source111='):])

