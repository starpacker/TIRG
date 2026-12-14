from pathlib import Path
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
here=Path(__file__).resolve().parent
def work(arg):
 i,g=arg
 out=here/f'col{i}_{g}.txt'
 if out.exists():return
 a,e,y=load(i)
 vals=[]
 for j,t in enumerate(Y):
  for r in (0,1):
   target=t[::1-2*r]*((-1)**(g&1))*np.where((np.abs(qv-19)<.1) & bool(g&2),-1,1)
   if g&4:target=target.conj()
   x,w=replace(a,e,y,target)
   val=score(x,w,target)
   if r:val=val[[0,2,1]]
   vals.append(val)
   rows.clear()
 tmp=out.with_suffix('.part')
 np.savetxt(tmp,vals)
 tmp.replace(out)
 print(i,g,flush=True)
exec((here.parent/'research149/match.py').read_text().split('def run(i)')[0])
if __name__=='__main__':
 import time
 from concurrent.futures import ProcessPoolExecutor
 t0=time.time()
 with ProcessPoolExecutor(max_workers=5) as p:
  for _ in p.map(work,[(i,g) for g in [1,2,3,4,5,6,7] for i in range(8)]):print(time.time()-t0,flush=True)
