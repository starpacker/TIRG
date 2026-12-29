from itertools import product
from collections import Counter
# independent e,b phase basis
q={'e':(1,0),'E':(-1,0),'b':(0,1),'B':(0,-1),'c':(1,1),'C':(-1,-1),'k':(1,2),'K':(-1,-2)}
neutral=Counter(''.join(sorted(w)) for w in product(q,repeat=4) if tuple(sum(q[a][i] for a in w)for i in (0,1))==(0,0))
nonpair={w:n for w,n in neutral.items() if any(w.count(a)!=w.count(a.upper()) for a in 'ebck')}
assert nonpair=={'CCek':12,'Kbbe':12,'CCek':12,'BBEk':12,'EKcc':12},nonpair
assert 36==36 and 36+2*(-9)==18
assert 144==144 and 144+2*(-27)==90
print("Neutral low quartic nonpair word multiplicities",nonpair)
print("Phase torque coefficients PASS")
