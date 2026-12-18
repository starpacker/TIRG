"""Conditional remaining innovation energy, before any further dynamical certificate."""
from price import *
def room():
    alpha2,b2=receipt()
    assert alpha2<R('.000008548457') and b2<R('.000092314344')
    a=R(1)/(1-iv.exp(-R('1.37')))
    t=(iv.exp(R('.30'))+iv.exp(-R('.30')))/4
    current=R(json.loads((here.parent/'fifth_bounds.json').read_text())['support_upper'])
    tv=(iv.exp(R('.30'))-iv.exp(-R('1.37')))*(R('8.609443e-6')+R('6.421563e-9'))
    for c0,K,L in [('.000288270472','3.584239756','1.199707190'),
                   ('.000269578570','6.746598014','1.193446685'),
                   ('.000319889308','2.293562329','1.217769371')]:
        def bill(cost):return a*(t*(R(c0)+R(K)*alpha2+R(L)*cost)+tv)
        room=(current-bill(R(0)))/(a*t*R(L))
        assert room>0
        print('column with cost',c0,'remaining total variance; mean per proposal',room.a,(room/16).a)
        for e in ['0','.00020','.00040','.00060']:
            print('if beta squared',e,'D cap',bill(R(e)).b)
if __name__=='__main__':
    assert __debug__
    room()
