"""Deterministic replays for the multi-step comparison, hidden angle and B legs."""
from suite import *
if __name__=='__main__':
    for folder,names in [('a_dynamic','multi_quote reject_prices harmonic_checks azimuth azimuth_price azimuth_check azimuth_controls'),
                         ('a_multi_review','algebra intervals ledger'),
                         ('b_time','verify b_mass'),
                         ('b_time_review','direct bill mass')]:
        for name in names.split():
            p=folder+'/'+name
            run(p+'.py',p+'.txt',args=['--block'] if name=='direct' else [])
    run('fifth_bounds.py','logs/fifth.txt')
    if '--cold' in sys.argv:
        run('b_time/formal.py',args=['replay'])
