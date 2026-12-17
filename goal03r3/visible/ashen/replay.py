"""Replay analytic bounds and diagnostic tests from isolated processes."""
from pathlib import Path
import os,subprocess,sys
base=Path(__file__).resolve().parent
def replay():
    env=dict(os.environ,PYTHONUTF8='1',PYTHONIOENCODING='utf-8',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    todo=[['flow.py'],['checks.py'],['direction.py','full'],['transport.py']]
    if len(sys.argv)>1:
        assert sys.argv[1:]==['full']
        todo.append(['static.py','check'])
    for cmd in todo:
        print('python -B',' '.join(cmd),flush=True)
        subprocess.run([sys.executable,'-B',*cmd],cwd=base,check=True,env=env)
if __name__=='__main__':replay()
