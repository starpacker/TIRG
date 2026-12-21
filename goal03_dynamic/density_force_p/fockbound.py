"""Gaussian rotation-equivariant scalar moment bound. Inputs are squared norms."""
import json,math
from pathlib import Path
from functools import cache
import numpy as np
def fall(n,j):
    return math.prod(range(n-j+1,n+1))if n>=j else 0
def bounds(energy,flat=None,limit=64):
    """energy[d]=E|F_d|^2 at nonzero momentum. flat[d,a] bounds the squared
    operator norm of the a|(d-a) flattening of the ordered Re F_d tensor,
    before multiplying by d!. Omitted keys use its HS norm squared.
    """
    assert limit>=2 and limit%2==0 and not float(energy[0])
    if flat is None:flat={}
    size=(len(energy)-1)*limit//2+1
    A=np.zeros((size,size))
    for d,w in enumerate(energy):
        if not d or not w:continue
        v=float(w)/2.
        cap=v/math.factorial(d)
        b={i:min(cap,float(flat.get((d,i),cap)),float(flat.get((d,d-i),cap)))for i in range(1,d)}
        assert min(b.values(),default=0.)>=0
        pure=np.zeros(size)
        for n in range(size):
            pure[n]=v+(pure[n-d]if n>=d else 0.)
            for a,r in b.items():
                pure[n]+=math.comb(d,a)**2*math.factorial(a)*fall(n,d-a)*r
                m=n+d-2*a
                if n>=a and m<size:A[m,n]+=math.comb(d,a)*math.sqrt(fall(n,a)*fall(m,d-a)*r)
            if n+d<size:
                A[n+d,n]+=math.sqrt(pure[n]);A[n,n+d]+=math.sqrt(pure[n])
    u=np.zeros(size);u[0]=1.
    out={}
    for n in range(1,limit//2+1):
        u=A@u
        out[2*n]=float(np.linalg.norm(u)**(1/n)*(4**n/math.comb(2*n,n))**(.5/n))
    return out
@cache
def drift(b,p):
    """For integer even p=2,...,64, one of the three physical nonzero readouts only."""
    key={(0,0,1):'a',(0,1,1):'d',(0,1,2):'c'}[tuple(sorted(map(abs,b)))]
    assert p%2==0 and 2<=p<=64
    return json.loads((Path(__file__).parent/'creator.json').read_bytes())[key]['higher'][str(p)]
