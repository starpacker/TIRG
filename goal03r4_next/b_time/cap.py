"""Angular action tails and parity-separated single-step T4 errors."""
import sys
from pathlib import Path
from fractions import Fraction as F
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'a_lower/layer'))
import t4
from mpmath import iv
from math import ceil
if __name__=='__main__':
    t4.T.prob=t4.prob
    for k in [45,50,55,60,65,70,75,80,85,90]:
        v=t4.T.prices(F(k,100))
        row=[ceil(float(r.b)*10**9) for r in v]
        assert all(r<iv.mpf(s)/10**9 for r,s in zip(v,row))
        if k==55:assert row==[839,1356]
        print('RMS',k,*row,flush=True)
    t4.T.rebase.guard()
