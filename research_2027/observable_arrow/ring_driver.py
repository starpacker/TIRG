"""M2 optical simulator. Only sorted observations cross the pipe."""
import argparse
import ctypes
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

ROOT=Path(__file__).resolve().parent
PARAMS={"A":(1.1,.3,.25,.7,.9),"B":(.8,.45,.4,.85,.7),
        "C":(1.4,.2,.15,.6,1.05),"D":(1.1,.3,.25,.7,0.)}
DIGEST="d73d5584e1f6a88a50a4f38c8c0b3287116390d954d0c5742e4e27511809dd84"

def schedule(path):
    seed=Path(path).read_text().strip()
    if len(seed)!=64 or hashlib.sha256(seed.encode()).hexdigest()!=DIGEST:
        raise ValueError("draw does not match the pre-committed design")
    rng=np.random.Generator(np.random.PCG64(int(seed,16)))
    cells=[(k,n,6) for k in "ABC" for n in (5,9,17)]+[("A",33,4),("D",9,8)]
    tasks=[(k,n,int(t)) for k,n,m in cells for t in rng.permutation([1]*(m//2)+[-1]*(m//2))]
    S=2*rng.integers(0,2,len(tasks))-1
    return [(*tasks[j],int(S[j])) for j in rng.permutation(len(tasks))]

def compile_sampler(tmp):
    dest=str(Path(tmp)/"ring.so")
    subprocess.run(["g++","-std=c++17","-O3","-Wall","-Wextra","-fopenmp",
                    "-fPIC","-shared","-march=native",str(ROOT/"ring.cpp"),"-o",dest],check=True)
    sampler=ctypes.CDLL(dest).simulate_ring
    array=lambda shape:np.ctypeslib.ndpointer(dtype=np.float64,shape=shape,flags="C_CONTIGUOUS")
    sampler.argtypes=[ctypes.c_int,array((5,)),ctypes.c_uint64,ctypes.c_int,ctypes.c_int,
                      ctypes.c_int,array((120000,6))]
    sampler.restype=ctypes.c_int
    return sampler

def run(path,threads):
    with tempfile.TemporaryDirectory() as tmp:
        sim=compile_sampler(tmp)
        with subprocess.Popen([sys.executable,"-B",str(ROOT/"ring_observer.py")],
                              stdin=subprocess.PIPE,stdout=subprocess.PIPE,cwd=tmp) as scorer:
            raw=np.empty((120000,6))
            print("id,s64,flag64,early64,all64,s32,flag32,early32,all32,ordered_drift",flush=True)
            for idx,(k,n,t,s) in enumerate(schedule(path)):
                if sim(n,np.array(PARAMS[k]),20270101801+idx,s,t,threads,raw):
                    raise ValueError("invalid trial")
                answer=[str(idx+1)]
                for col in [2,4]:
                    blinded=np.column_stack([raw[:,:2],np.sort(raw[:,col:col+2],axis=1)])
                    scorer.stdin.write(blinded.tobytes())
                    scorer.stdin.flush()
                    parts=scorer.stdout.readline().decode().strip().split()
                    if len(parts)!=4:
                        raise RuntimeError("scoring stage did not accept the trial")
                    answer.extend(parts)
                delta=(raw[14400:,2]**2-raw[14400:,3]**2).mean()
                print(",".join(answer+[f"{delta:.12g}"]),flush=True)
            scorer.stdin.close()
            if scorer.wait()!=0:
                raise RuntimeError("scoring failed")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("draw")
    p.add_argument("--threads",type=int,default=7)
    args=p.parse_args()
    if not 1<=args.threads<=64:
        raise ValueError("expected 1..64 threads")
    run(args.draw,args.threads)
