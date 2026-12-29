from itertools import product
q={'e':(1,0),'E':(-1,0),'b':(0,1),'B':(0,-1),'c':(1,1),'C':(-1,-1)}
def mons(n):
 return {''.join(sorted(w)) for w in product(q,repeat=n) if tuple(sum(q[a][i] for a in w)for i in (0,1))==(1,2)}
assert mons(2)=={'bc'}
assert mons(4)=={'Bbbc','Cbcc','Ebce'}
assert mons(6)=={'BBbbbc','BCbbcc','BEEccc','BEbbce','CCbccc','CEbcce','Cbbbee','EEbcee'}
print("Exact degree2/4 aligned and degree6 two unaligned charged monomials PASS")
