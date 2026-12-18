"""Replay all deterministic pricing layers in isolated Python imports."""
from pathlib import Path
import os,subprocess,sys
here=Path(__file__).resolve().parent
def run(task):
    data=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/(task+'.py'))],
            env={**os.environ,'OMP_NUM_THREADS':'1','OPENBLAS_NUM_THREADS':'1','MKL_NUM_THREADS':'1'})
    old=(here/(task+'.txt')).read_bytes()
    assert old.replace(b'\r',b'')==data.replace(b'\r',b''),task
    print(task,'PASS',flush=True)
if __name__=='__main__':
    assert __debug__
    for task in ('checks','leg','transfer','cap','lags','price'):run(task)
