"""Reference B decision rule, fixed R3 operating point. No model simulation.

Run: python3 decide_b.py < films.jsonl
One JSON line = one five-frame movie. Each frame contains three [real, imag]
pairs for k=(1,0,0),(1,1,0),(-2,-1,0) in the engineering units of
goal03_dynamic/density_tri_variance/PROOF.md, including the original sensor
noise. All movies have the same unknown direction. The order of frames
within each movie matters. Read FINITE_N_R3_ZH.md for the assumptions.
The proof is in real arithmetic with ideal randomization. This standard
library reference uses binary64, not an interval-certified implementation.
"""
import json
import math
import random
import sys

COUNT = 28200
M0 = 0.000005221196
T = 58
H = .004

def weight(u, w):
    gap = 81 - 2*u
    integral = math.exp(-H*u) * (-math.expm1(-H*gap)) / gap
    return H*w/integral

WEIGHTS = tuple(weight(u, w) for u,w in zip((12,21,48),(-.115,-.195,-.92)))

def parse_frame(row):
    if not isinstance(row,list) or len(row) != 3:
        raise ValueError("expected three Fourier coordinates")
    values=[]
    for pair in row:
        if (not isinstance(pair,list) or len(pair)!=2 or
                any(type(x) not in (int,float) or not math.isfinite(x) for x in pair)):
            raise ValueError("expected a pair of finite numbers")
        values.append(complex(*pair))
    return tuple(values)

def witness(movie):
    if not isinstance(movie,list) or len(movie)!=5:
        raise ValueError("expected five frames")
    f = [parse_frame(row) for row in movie]
    terms = []
    for left,right in zip(f,f[1:]):
        for i,j,k in ((0,1,2),(1,2,0),(2,0,1)):
            term = left[j]*left[k]*right[i] - right[j]*right[k]*left[i]
            terms.append(WEIGHTS[i]*term.real)
    result = math.fsum(terms)/4
    if not math.isfinite(result):
        raise ArithmeticError("nonfinite statistic")
    return result

def threshold(rng):
    """One draw for the entire decision, not one draw per movie."""
    while True:
        u = rng.random()
        y = u/(1-u)
        x = math.pi*(1-y)/2
        acceptance = 1.0 if x==0 else (math.sin(x)/x)**2
        if rng.random() < acceptance:
            return math.copysign(math.pi*y/T, rng.random()-.5)

def decide(lines, rng=None):
    stats=[]
    for line in lines:
        if len(stats)==COUNT:
            raise ValueError(f"expected exactly {COUNT} records")
        stats.append(witness(json.loads(line)))
    if len(stats)!=COUNT:
        raise ValueError(f"expected exactly {COUNT} records")
    if rng is None:
        rng=random.SystemRandom()
    v=threshold(rng)
    total=math.fsum(stats)
    decision=total+math.sqrt(COUNT*M0)*v
    if not math.isfinite(decision):
        raise ArithmeticError("nonfinite decision")
    positive=decision>0 or (decision==0 and rng.random()>=.5)
    return {"n":COUNT,"sum_O":total,"dither":v,"direction":"forward" if positive else "reverse"}

if __name__=="__main__":
    print(json.dumps(decide(sys.stdin), allow_nan=False))
