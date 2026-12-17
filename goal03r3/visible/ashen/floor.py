"""Quantify the resolution imposed by this particular upper-bound formula."""
from quote import R,F,iv,rr,static,prices,sharp,transport,fee
import sys
def floor(rows=None,dynamic='.000430'):
    if rows is None:rows=[F(0)]*4
    best=R(1)
    for (tau,L,_,_,_),(w,C),row in zip(prices(),sharp(),rows):
        b=C*(R(dynamic)+rr(row))/(1-iv.exp(-L))+fee(w)
        best=min(best,b.a)
    print('lower bound on upper formula; required A lower for illustrative width .128',
          best,(best*iv.exp(-R('.128'))).a)
    if dynamic=='.000430':
        assert best>R('.00219996') and best*iv.exp(-R('.128'))>R('.0019356')
def threshold(rows,dynamic='.000430'):
    # Root with respect to the combined RMS after one-step T4 transfer.
    limit=R('.007767248')
    cut=R(0)
    for (tau,L,_,_,_),(w,C),row in zip(prices(),sharp(),rows):
        head=(limit-fee(w))*(1-iv.exp(-L))/C-R(dynamic)-rr(row)
        for _,s,h in transport:
            a=tau*R(s)/1000
            for k in range(20,61):
                g=R(k)/4
                b=(2*tau*g+R('3.31'))*R(h)/10**6
                d=head-tau*4*8**8/10**10*R('2.559')**10/g**8
                if d<=0:continue
                root=2*d/(b+iv.sqrt(b*b+4*a*d))/8
                cut=max(cut,root.a)
    print('sufficient combined RMS (strictly below, after transfer) for original A reduction',cut)
if __name__=='__main__':
    floor()
    if len(sys.argv)>1:
        assert sys.argv[1:] in (['full'],['prefix'])
        rows=static()
        if sys.argv[1]=='prefix':
            print('16-index historical event')
            floor(dynamic='.000334050')
            floor(rows,dynamic='.000334050')
            threshold(rows,dynamic='.000334050')
        else:
            floor(rows)
            threshold(rows)
