"""Rebuilt camera B endpoint. In a clean interpreter pass even, odd, stop as Fractions.
Returns (mean lower / .004, true second upper, KL lower), interval endpoints.
"""
import sys
from pathlib import Path
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here))
import drifts
from drifts import S,R,rr,iv
from functools import lru_cache
@lru_cache(None)
def inputs(mode,cold):
    # Failure of the new static certificates is fatal. No historical minimum.
    sys.path.insert(0,str(S.root/'gibbs_fix'))
    import honest
    assert honest.angular()
    drifts.start(mode)
    name={'variance':'drifts.txt','fresh':'fresh.txt'}[mode]
    raw=(here/name).read_bytes()
    rows=raw.decode('utf-16' if raw[:2]==b'\xff\xfe' else 'utf-8-sig').splitlines()
    assert rows[0].startswith('D calendar, grid size, first entry '+mode+' ')
    assert rows[-1].startswith('drift and fees up in 1e-16 ')
    z=list(map(int,rows[-1].split()[6:]))
    assert len(z)==18 and min(z)>0
    if cold:
        actual=drifts.receipts()
        assert all(u<=v for u,v in zip(actual,z))
    return [R(x)/10**16 for x in z]
def price(even,odd,stop,verbose=True,cold=False,mode='variance'):
    *r,loss,extra=inputs(mode,cold)
    C=drifts.C
    S.check()
    N=C.n48(F(even),F(odd),False)
    radii=[C.radius(N,k) for k in range(17)]
    assert all(v<R('.213') for v in radii)
    mv=C.prices16(radii,verbose)
    y=R(0)
    for d,v in zip(r,mv):y=iv.sqrt((y+d)**2+v)
    nx=C.noise(radii[16])
    mismatch=R('.48')**2*R('3.26155e-8')
    second=(y*y+nx+extra+mismatch).b
    mu=(C.P.num(stop)-loss).a
    assert mu>0 and R('.48')*mu/250<second
    kl=(2*(mu/250)**2/second).a
    if verbose:
        print('window N, even weights at ends',*[float(x.b) for x in (N,radii[0],radii[16])])
        print('clean, noise, hit+early, mismatch',*[float(x.b) for x in (y*y,nx,extra,mismatch)])
        print('debit in normalized mean',loss.b)
        print('mean / .004, second, KL',mu,second,kl,flush=True)
    S.check()
    return mu,second,kl
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('--cold',action='store_true')
    parser.add_argument('--mode',choices=('variance','fresh'),default='variance')
    parser.add_argument('even')
    parser.add_argument('odd')
    parser.add_argument('stop')
    args=parser.parse_args()
    print('conditional on input (even T4, odd T4, normalized stop)',args.even,args.odd,args.stop,flush=True)
    price(F(args.even),F(args.odd),F(args.stop),cold=args.cold,mode=args.mode)
