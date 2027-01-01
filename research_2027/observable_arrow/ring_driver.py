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

def schedule(path,digest=DIGEST):
    seed=Path(path).read_text().strip()
    if len(seed)!=64 or hashlib.sha256(seed.encode()).hexdigest()!=digest:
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

RATIO_DIGEST="ef0a27041ddc911beeed834cedb63476154b1defe734bc293a8311963fbb4018"

def run(path,threads,ratio=False):
    observer="ratio_observer.py" if ratio else "ring_observer.py"
    digest=RATIO_DIGEST if ratio else DIGEST
    first=20270102801 if ratio else 20270101801
    fields=["s","flag","early","all"]
    if ratio:
        fields+=["ratio","bad","imag","D","den","J"]
    with tempfile.TemporaryDirectory() as tmp:
        sim=compile_sampler(tmp)
        with subprocess.Popen([sys.executable,"-B",str(ROOT/observer)],
                              stdin=subprocess.PIPE,stdout=subprocess.PIPE,cwd=tmp) as scorer:
            raw=np.empty((120000,6))
            print(",".join(["id"]+[v+k for k in ("64","32") for v in fields]+["ordered_drift"]),flush=True)
            for idx,(k,n,t,s) in enumerate(schedule(path,digest)):
                if sim(n,np.array(PARAMS[k]),first+idx,s,t,threads,raw):
                    raise ValueError("invalid trial")
                answer=[str(idx+1)]
                for col in [2,4]:
                    blinded=np.column_stack([raw[:,:2],np.sort(raw[:,col:col+2],axis=1)])
                    scorer.stdin.write(blinded.tobytes())
                    scorer.stdin.flush()
                    parts=scorer.stdout.readline().decode().strip().split()
                    if len(parts)!=len(fields):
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
    p.add_argument("--ratio",action="store_true")
    args=p.parse_args()
    if not 1<=args.threads<=64:
        raise ValueError("expected 1..64 threads")
    run(args.draw,args.threads,args.ratio)
