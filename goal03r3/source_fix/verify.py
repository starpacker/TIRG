"""Reproduce downstream prices with the primary T4 receipt at its published precision."""
import sys
import subprocess
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
def run(*args):
    print(' '.join(args),flush=True)
    subprocess.run([sys.executable,'-X','utf8','-B','-u',*args],cwd=here,check=True)
def prices(even,odd):
    run('bound_a.py',even,odd)
    run('bridge_new.py',even,odd)
if __name__=='__main__':
    assert len(sys.argv)==1
    run('source.py')
    run('t4_check.py')
    # No recomputation of the main order-statistic pricing within this script.
    # Compare these two input ceilings with weakdual/m_shift.py before use.
    prices('.000132441733382','.000261850750913')
