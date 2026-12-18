"""Rational receipts for the passive and fixed-drive asymptotic constants
and finite-horizon transport. No trajectories."""
from suite import *
if __name__=='__main__':
    for folder,names in [('memory_four','pair check'),
                         ('memory_rate','bounds second'),
                         ('memory_response','inputs verify contrast split checks')]:
        for name in names.split():
            p=folder+'/'+name
            run(p+'.py',p+'.txt')
