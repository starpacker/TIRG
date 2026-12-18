"""T4 and auxiliary H(.9), with the new pointwise static tails."""
from pathlib import Path
import sys
from fractions import Fraction as F
root=Path(__file__).resolve().parents[3]
sys.path[:0]=[str(root),str(root/'goal03r3/source_fix')]
from goal03r4_next.a_lower.cone import force
import t4_check as T
from mpmath import iv
iv.dps=47
rr=T.rr
old=T.prob
def prob(x):
    if x<F('.20') or x>=F('3.0'):return old(x)
    return min(old(x).b,rr(force.probability(x)).b)
def run():
    T.prob=prob
    for d in ('.9','.7','.8','1','14'):
        v=T.prices(d)
        print('one-step H',d,*v,flush=True)
    T.rebase.guard()
if __name__=='__main__':run()
