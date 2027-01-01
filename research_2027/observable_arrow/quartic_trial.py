"""Run the previously specified 24 nonlinear M2 tests. No external inputs."""
from pathlib import Path
import argparse
import ctypes
import subprocess
import tempfile
import numpy as np
from pooled import estimate

BASE=20270101401
TARGET=5.0626630252

def solve_batch(rows,col):
    groups={}
    for lo,hi in zip((0,9600,14400,80400),(9600,14400,80400,120000)):
        d=rows[lo:hi]
        assert d[:,1].sum()==0
        groups[lo>=14400,(int(lo in (9600,80400)),)]=d[:,[0,2,col]]
    try:
        ans=estimate(groups,1,3,2.7,.4)
        assert np.isfinite(ans["entropy_density_raw"])
        return ans["entropy_density_raw"],0,ans["consistent_signs"]
    except (ValueError,np.linalg.LinAlgError):
        return 0.,1,False

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--threads",default=6,type=int)
    args=parser.parse_args()
    if not 1<=args.threads<=64:
        raise ValueError("threads outside [1,64]")
    with tempfile.TemporaryDirectory() as tmp:
        dest=str(Path(tmp)/"quartic.so")
        subprocess.run(["g++","-O3","-std=c++17","-fopenmp","-Wall","-Wextra",
                        "-fPIC","-shared","-o",dest,str(Path(__file__).with_name("quartic.cpp"))],check=True)
        lib=ctypes.CDLL(dest)
        obs=lib.observe
        obs.argtypes=[ctypes.c_uint64,np.ctypeslib.ndpointer(dtype=np.float64,
                      shape=(120000,6),flags="C_CONTIGUOUS"),ctypes.c_int]
        obs.restype=ctypes.c_int
        rows=np.empty((120000,6))
        results=[]
        print("seed S raw_score calibrated_score s32 s64 s128 flags32 flags64 flags128",flush=True)
        for seed in range(BASE,BASE+24):
            S=obs(seed,rows,args.threads)
            assert np.isfinite(rows).all()
            d=rows[14400:80400]
            raw=4*np.mean(d[:,1]*d[:,2]*d[:,3])
            out=[solve_batch(rows,k) for k in (5,4,3)]
            vals,fail,ok=np.array(out).T
            results.append((S,raw,vals,fail,ok))
            print(seed,S,*(f"{x:.9f}" for x in (raw,S*raw,*vals)),
                  *(int(f)+2*int(not v) for f,v in zip(fail,ok)),flush=True)
        vals=np.array([r[2] for r in results])
        fail=np.array([r[3] for r in results])
        ok=np.array([r[4] for r in results])
        print("level mean rel_bias rel_rmse within_10pct fallback bad_signs")
        for j,k in enumerate((32,64,128)):
            e=vals[:,j]/TARGET-1.
            print(k,*(f"{v:.8f}" for v in (vals[:,j].mean(),e.mean(),np.sqrt(np.mean(e**2)))),
                  (abs(e)<=.1).sum(),int(fail[:,j].sum()),int((1-ok[:,j]).sum()))
        for j,k in enumerate((32,64)):
            d=(vals[:,j]-vals[:,j+1])/TARGET
            print("paired",k,2*k,"rel_mean %.9f rel_rms %.9f max_abs %.9f"%
                  (d.mean(),np.sqrt((d*d).mean()),max(abs(d))))
        raw=np.array([r[1] for r in results])
        cal=np.array([r[0] for r in results])*raw
        print("raw_positive",sum(raw>0),"calibrated_positive",sum(cal>0),
              "mean_calibrated %.9f"%cal.mean())

if __name__=="__main__":
    main()
