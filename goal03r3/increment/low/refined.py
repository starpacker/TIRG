"""B endpoint with the weighted-charge displacement and polarized proposal variance."""
import argparse
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from goal03r3.increment.low.price import rounded,estimate,R
from polar import refined_detail

def price(stop=R('.0004406207'),verbose=True,cold=False):
    if not hasattr(stop,'_mpi_'):stop=R(str(stop))
    r,loss,extra=rounded(cold)
    m=estimate(r,extra,*refined_detail(verbose))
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
