"""Run all checks with no physical samples or proposals."""
from pathlib import Path
import subprocess,sys,os
os.environ['OPENBLAS_NUM_THREADS']='1'
base=Path(__file__).resolve().parent
def run():
    for item in ['../goal03r18/cert.py','../goal03r19/bridge.py','shift.py','mh.py','spectral.py --diagnostic','edgeclock.py']:
        print('running',item,flush=True)
        subprocess.run([sys.executable,'-B','-X','utf8',*item.split()],cwd=base,check=True)
if __name__=='__main__':run()
