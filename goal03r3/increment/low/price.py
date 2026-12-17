"""Current B endpoint. The argument stop is the pre-transfer mean divided by .004."""
from pathlib import Path
from fractions import Fraction as F
import argparse
import re,sys
sys.path.insert(0,str(Path(__file__).resolve().parent))
from calendar_prices import R,estimate,terms,budget
from charge import detail

def rounded(cold=False):
    """Round the archived 16 drifts and two fees upward to 10^-16."""
    rows=(Path(__file__).resolve().parent/'calendar_prices.txt').read_text('utf8').splitlines()
    assert rows[0]=='stop,res 85 6'
    def intervals(s):
        return [F(v) for v in re.findall(r'\[[^,]+, ([0-9.]+)\]',s)]
    def up(x):
        n=10**16
        return R(-((-x.numerator*n)//x.denominator))/n
    r=[]
    for j in range(16):
        line=rows[1+j]
        assert line.startswith('age, r '+str(48+j)+' [')
        x,=intervals(line)
        r.append(up(x))
    loss,extra=map(up,intervals(rows[17]))
    if cold:
        recomputed=terms(85,6)
        actual=budget(85)
        assert all(x<=y for x,y in zip(recomputed+list(actual),r+[loss,extra]))
    return r,loss,extra

def price(stop=R('.0004406207'),verbose=True,cold=False):
    if not hasattr(stop,'_mpi_'):stop=R(str(stop))
    r,loss,extra=rounded(cold)
    m=estimate(r,extra,*detail())
    mu=stop-loss
    assert mu>0
    kb=2*(mu/250)**2/m
    if verbose:
        print('camera amplitude .48, action .85, preparation 48, main clock 2.24')
        print('normalized mean debit, second debit',loss.b,extra.b)
        print('normalized lower, second upper, KL lower',mu.a,m.b,kb.a)
    return mu.a,m.b,kb.a

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--cold',action='store_true')
    p.add_argument('--stop',default='.0004406207')
    args=p.parse_args()
    price(args.stop,cold=args.cold)

