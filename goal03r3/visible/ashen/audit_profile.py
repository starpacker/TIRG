"""Integer coefficient audit of the projected polynomial in profile.cu.
No CUDA device, Gaussian points or trajectories. The comparison is on
the complete support of the finite Fourier model, including the zero mode.
"""
from pathlib import Path
from itertools import product
from collections import Counter,defaultdict
from hashlib import sha256
import os,sys
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[name]='1'
root=Path(__file__).resolve().parents[1]/'profile'
sys.path.insert(0,str(root))
import ether
def main():
    for item in (root/'freeze.sha256').read_text('utf-8-sig').splitlines():
        value,name=item.split()
        assert sha256((root/name).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==value
    wave=[x for x in product(range(-3,4),repeat=3) if sum(j*j for j in x)<=9]
    K=[9*sum(j*j for j in x) for x in wave]
    assert ether.wave.tolist()==[list(x) for x in wave]
    def bit(i):
        return (1<<min(i,122-i)) if K[i]==45 else 0
    def add(x,y):return tuple(u+v for u,v in zip(x,y))
    def sub(x,y):return tuple(u-v for u,v in zip(x,y))
    key=lambda x:sum((z+6)*w for z,w in zip(x,(169,13,1)))
    assert len(wave)==123 and all(wave[122-i]==tuple(-z for z in x) for i,x in enumerate(wave))
    keys={x:i for i,x in enumerate(wave)}
    pairs=defaultdict(list)
    for i,x in enumerate(wave):
        for j,y in enumerate(wave):pairs[add(x,y)].append((i,j))
    modes=sorted(pairs)
    assert len(modes)==829 and modes[414]==(0,0,0)
    assert [key(x) for x in modes]==sorted(set(key(x) for x in modes))
    assert all(key(modes[828-i])+key(x)==2196 for i,x in enumerate(modes))
    assert [keys[x] for x in modes[:415] if x in keys]==list(range(62))
    doubled={add(x,x):i for i,x in enumerate(wave) if bit(i)}
    first=second=third=kept=0
    for i,x in enumerate(wave):
        # Direct projection of each ordered pair under independent signs.
        direct=Counter()
        device=Counter()
        for j,k in pairs[x]:
            value=K[j]+K[k]-K[i]
            if not (bit(i)^bit(j)^bit(k)):direct[tuple(sorted((j,k)))]+=value
            if (i==61) or (not bit(i) and not bit(j) and not bit(k)):
                device[tuple(sorted((j,k)))]+=value
            first+=1
        assert direct==device
        direct=Counter()
        device=Counter()
        for j,y in enumerate(wave):
            t=sub(x,y)
            allow=(not bit(i) and not bit(j)) or (bit(i) and j in (i,122-i))
            for a,b in pairs[t]:
                triple=tuple(sorted((j,a,b)))
                second+=1
                if bit(i)^bit(j)^bit(a)^bit(b)==0:direct[triple]+=1
                if allow and not bit(a) and not bit(b):device[triple]+=3 if bit(i) else 1
            if bit(j):device[tuple(sorted((i,j,122-j)))]+=3
            if allow and t in doubled:
                a=doubled[t]
                device[tuple(sorted((j,a,a)))]+=3
        if bit(i):device[tuple(sorted((i,i,122-i)))]-=6
        assert direct==device,(i,direct-device,device-direct)
        third+=sum(direct.values())
    i,j,k,C,*_=ether.tables()
    for a,b,c,val in zip(i,j,k,C):
        counts=Counter(min(u,122-u) for u in (int(a),int(b),int(c)) if bit(int(u)))
        valid=all(v%2==0 for v in counts.values())
        kept+=int(valid)
        assert val[16]==(val[15] if valid else 0)
    print('profile hashes, coordinates, complete active and cubic group identities verified')
    print('ordered active pairs, ordered triples, retained triples, retained trial monomials',
          first,second,third,kept)
if __name__=='__main__':main()
