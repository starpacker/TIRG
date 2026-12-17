"""Fingerprints, arithmetic cap and engineering sensitivity."""
from functional import R,rr,iv,p,transfer
from fractions import Fraction as F
def main():
    u=p.static()
    z=rr(u)+R('.000334050')+p.barrier()
    k=R('3.415')/(1-iv.exp(-R('1.37')))
    c=p.prior.fee(R('.60'))
    floor=k*z+c
    target=floor/iv.exp(R('.128'))
    print('reported floor, required lower for illustrative width',floor,target)
    for e,o in [(0,0),(150000,0),(0,260000),(150000,150000),(150000,260000),(260000,260000)]:
        r=p.prior.residual(e,o)
        old=p.transfer(r)[0]
        cost,j,_,_=transfer(r)
        a=k*(z+cost)+c
        js=R('.799')*(z+cost)/(1-iv.exp(-R('1.37')))
        print('T4, threshold, former cap price, new price, A (cap), A, JS',
              *map(float,(e,o,j,old,cost,(k*(z+old)+c).b,a.b,js.b)))
if __name__=='__main__':main()
