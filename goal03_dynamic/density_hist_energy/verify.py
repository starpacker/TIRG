"""Independent orbit, degree and elementary price checks on rounded receipts."""
from fractions import Fraction as F
from pathlib import Path
from itertools import permutations
import json
root=Path(__file__).resolve().parent
def read(path):return json.loads((root/path).read_bytes())
def check():
    raw=read('rotated.json');res=read('checked.json');sigma=F(read('../density_prefix/tail.json')['sigma'])
    for c in 'AB':
        for sign,key in [('plus','P'),('minus','N')]:
            row=raw[c][sign];b=res[c][key]
            p=list(map(F,row['orbit']))
            m=list(map(F,row['by_degree']))
            assert len(p)==24 and len(m)==13
            # Camera lies in xy-plane. Flipping z changes neither side. Inversion is also free.
            perms=list(permutations(range(3)))
            def index(perm,s):return 4*perms.index(perm)+2*int(s[1]==s[0])+int(s[2]==s[0])
            for a in perms:
                for i in (-1,1):
                    for j in (-1,1):
                        s=(1,i,j)
                        inv=tuple(a.index(t)for t in range(3))
                        val=p[index(a,s)]
                        assert val==p[index(inv,tuple(s[t]for t in inv))]
                        for u in [2,a.index(2)]:
                            flip=tuple(v*(-1 if t==u else 1)for t,v in enumerate(s))
                            assert val==p[index(a,flip)]
            assert p[3]==F(row['origin'])
            unit=F(1,10**18)
            mid=F(row['mean'])
            assert -unit<sum(p)/24-mid<unit and -unit<sum(m)-mid<13*unit
            assert -unit<sum(i*v for i,v in enumerate(m))-F(row['first_degree_moment'])<78*unit
            x=F(read('../density_hist_hs/moments.json')[c][sign]['fourth'])
            y=F(b['actual_fourth'])
            assert y>=x and (y-x)**2>=sigma*sigma*(16*mid-x*x)
            assert F(b['matrix_rms'])**2>=F(b['base'])-F(b['delta_lower'])-2*unit
            print(c,sign,'checked')
if __name__=='__main__':check()
