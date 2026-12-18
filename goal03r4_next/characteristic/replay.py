"""Run the local deterministic checks, preserving checked-in text unless --save is requested."""
import os,sys,subprocess
from pathlib import Path
from time import perf_counter
assert __debug__
base=Path(__file__).resolve().parent
env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',PYTHONUTF8='1')
for name in ['budget','slice','crosscheck','controls','wick','price','pairs','tubes','pair_checks','ensemble','cap']:
    start=perf_counter()
    data=subprocess.check_output([sys.executable,'-B','-X','utf8',str(base/(name+'.py'))],env=env).replace(b'\r\n',b'\n')
    out=base/(name+'.txt')
    print(name,'passed, seconds',round(perf_counter()-start,2))
    if '--save' in sys.argv:out.write_bytes(data)
    else:
        print('exact output comparison',data==out.read_bytes().replace(b'\r\n',b'\n'))
        if '--show' in sys.argv:print(data.decode('utf8'))
