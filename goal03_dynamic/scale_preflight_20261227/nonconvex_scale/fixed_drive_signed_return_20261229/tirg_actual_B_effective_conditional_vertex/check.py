from itertools import product
charges={'e':(1,0),'E':(-1,0),'b':(0,1),'B':(0,-1),'c':(1,1),'C':(-1,-1)}
def mons(n,q):
 return {''.join(sorted(w)) for w in product(charges,repeat=n) if tuple(sum(charges[k][i] for k in w) for i in (0,1))==q}
assert mons(2,(1,0))=={'Bc'}
assert mons(2,(0,1))=={'Ec'}
assert mons(2,(1,1))=={'be'}
assert mons(3,(0,0))=={'Cbe','BEc'}
print("Unique degree-two charged triads and degree-three neutral pair PASS")
