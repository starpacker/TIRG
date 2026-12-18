"""Static four-label B quotient support and independent checks."""
from suite import *
if __name__=='__main__':
    for folder,names in [('gauge','nodes wick range_gate range_local init_tail'),
                         ('gauge_review','entropy fields mass'),
                         ('gate_review','tail coordinates')]:
        for name in names.split():
            target=folder+'/'+name
            run(target+'.py',target+'.txt' if (base/(target+'.txt')).exists() else None)
    run('gauge/support_fix.py',args=['compare'])
    run('gate_review/ledger.py',args=['--fullgate','--aligned'])
    run('fourth_bounds.py','logs/fourth.txt')
    if '--blocks' in sys.argv:
        run('gate_review/host.py',args=['0'])
        run('gate_review/ledger.py',args=['--aligned','--replay','0','64','127'])
    if '--cold' in sys.argv:
        run('gauge/support_fix.py',args=['cold','4'])
        run('gauge/aligned.py',args=['cold','3'])
        run('gauge/fullgate.py',args=['cold'])
