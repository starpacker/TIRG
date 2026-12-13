from pathlib import Path
from zipfile import ZipFile
import tempfile,sys
tmp=tempfile.TemporaryDirectory()
with ZipFile(Path(__file__).resolve().parents[1]/'archive/TIRG_D_ITER_013.zip') as z:
 for s in ['tensor_bound','stop','population','hazard','finite10','alternate10','chain_check','wing','chain']:
  z.extract('iter013/'+s+'.py',tmp.name)
base=Path(tmp.name)/'iter013'
sys.path.insert(0,str(base))
from hazard import *
def load(name,old,new):
 src=(base/(name+'.py')).read_text()
 assert src.count(old)==1
 if old!=new:
  src=src.replace('.070385','.068373').replace('.081545','.079212')
 ns={'__name__':name}
 exec(compile(src.replace(old,new),name,'exec'),ns)
 return ns
C='C=n*(m*X+up(v*(Y-X*X)))/2'
def forward():
 u=barrier()
 for mode in ('baseline','Hermite'):
  print(mode)
  f=load('finite10',C,C if mode=='baseline' else 'C=Y/24+n*n*(m*m+v)/2')
  for k in [1,0]:f['calc'](u,k)
def backward():
 a=load('alternate10','C=(j+1)*(2*m*b+I.sqrt(v*u))/2','C=(u+4*b*b)/24+(b*b+(j+1)**2*v)/2')
 delta=a['delta'](20000)
 assert delta<a['Q']('.0000323')
 a['check'](delta)
if __name__=='__main__':
 import os
 old=os.getcwd()
 try:
  os.chdir(base)
  for script in ['chain','chain_check']:
   exec((base/(script+'.py')).read_text(),{'__name__':script})
 finally:os.chdir(old)
 forward()
 backward()

