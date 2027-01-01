"""Continuous M2 film. Hidden sign and playback are not passed to the scorers."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import ctypes
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from ring_driver import PARAMS

ROOT=Path(__file__).resolve().parent
DIGEST="aaf931f8d85065c9f5437e3b3fb66e6fdb7ea1e03ecd030f70b9bdadf0e0f754"
N=120000
sizes=[8,3,1,53,32,3]
half=np.repeat(np.arange(6),sizes)
types=np.tile(np.r_[half,half[::-1]],N//200)
order=np.argsort(types,kind="stable")
groups=1-2*(np.arange(N)%2)
assert np.array_equal(types[::-1],types)
assert np.array_equal(groups[::-1],-groups)
assert np.array_equal(np.bincount(types),np.array(sizes)*(N//100))

def schedule(path):
    seed=Path(path).read_text().strip()
    assert hashlib.sha256(seed.encode()).hexdigest()==DIGEST
    rng=np.random.Generator(np.random.PCG64(int(seed,16)))
    cells=[(k,int(t)) for k in 'ABCD' for t in rng.permutation([1]*4+[-1]*4)]
    S=2*rng.integers(0,2,len(cells))-1
    return [(*cells[j],int(S[j])) for j in rng.permutation(len(cells))]

def observer_input(display,col):
    assert np.all((display[:,0]>0)==(types>=3))
    data=np.column_stack([display[:,0],groups,np.sort(display[:,col:col+2],axis=1)])
    return data[order]

def reverse(a):
    return a[::-1,:][:,[0,2,1,4,3]]

def run(path,threads):
    tasks=schedule(path)
    with tempfile.TemporaryDirectory() as tmp:
        dest=str(Path(tmp)/"movie.so")
        subprocess.run(["g++","-std=c++17","-O3","-Wall","-Wextra","-fopenmp",
                        "-fPIC","-shared","-march=native",str(ROOT/"movie.cpp"),"-o",dest],check=True)
        movie=ctypes.CDLL(dest).movie
        arr=lambda shape:np.ctypeslib.ndpointer(dtype=np.float64,shape=shape,flags="C_CONTIGUOUS")
        movie.argtypes=[arr((5,)),ctypes.c_uint64,ctypes.c_int,arr((N,5))]
        movie.restype=None
        def generate(idx):
            k,t,s=tasks[idx]
            raw=np.empty((N,5))
            movie(np.array(PARAMS[k]),20270103801+idx,s,raw)
            return raw if t==1 else reverse(raw)
        fields=['s','flag','early','all','ratio','bad','imag','D','den','J']
        print(",".join(["id"]+[v+k for k in ("64","32") for v in fields]+
                       ["duration","reversal_error"]),flush=True)
        with subprocess.Popen([sys.executable,"-B",str(ROOT/"ratio_observer.py")],
                              stdin=subprocess.PIPE,stdout=subprocess.PIPE,cwd=tmp) as observer:
            def evaluate(a,col):
                data=observer_input(a,col)
                observer.stdin.write(data.tobytes())
                observer.stdin.flush()
                parts=observer.stdout.readline().decode().strip().split()
                if len(parts)!=10:
                    raise RuntimeError("scoring failed")
                return np.array(parts,float)
            with ThreadPoolExecutor(threads) as pool:
                for j,raw in enumerate(pool.map(generate,range(len(tasks)))):
                    answer=[]
                    error=0.
                    flip=reverse(raw)
                    assert np.array_equal(raw,reverse(flip))
                    for col in (1,3):
                        a=evaluate(raw,col)
                        b=evaluate(flip,col)
                        b[[2,3,6]]*=-1
                        error=max(error,abs(a-b).max())
                        np.testing.assert_allclose(a,b,rtol=1.e-8,atol=1.e-9)
                        answer.extend(a)
                    answer.extend([60000+raw[:,0].sum(),error])
                    print(",".join([str(j+1)]+[f"{v:.12g}" for v in answer]),flush=True)
            observer.stdin.close()
            if observer.wait():
                raise RuntimeError("observer exited unexpectedly")

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("draw")
    p.add_argument("--threads",type=int,default=8)
    args=p.parse_args()
    if not 1<=args.threads<=32:
        raise ValueError("threads outside [1,32]")
    run(args.draw,args.threads)
