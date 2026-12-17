"""Optional 16-index trigger price, same units and argument order as quote.py.
Adds the finite-family risk stated in prefix_freeze.md and prefix.md.
"""
from quote import R,iv,_quote,static
def quote(even,odd,kappa=None,rows=None):
    extra=16*(R('.692')*R('.000017922201')+R('.000000332819'))
    dynamic=R('.000429479')-R('.00029918933')+extra
    assert dynamic<R('.000334050')
    print('including 16-index historical event, extra failure <=.000238')
    return _quote(even,odd,kappa,rows,R('.000334050'))
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:
        rows=static()
        for even,odd in [(0,0),(150000,150000),(150000,260000),(260000,260000)]:
            print('Hypothetical T4 inputs only.')
            quote(even,odd,rows=rows)
    else:
        assert len(sys.argv) in (3,4)
        print('Conditional on supplied RMS inputs, upstream events and arithmetic.')
        quote(*sys.argv[1:])
