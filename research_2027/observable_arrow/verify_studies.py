"""Re-evaluate pre-reveal CSVs against sealed seeds, independent Gibbs benchmarks
and the published result tables. No simulated trajectories are needed by default.
"""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np

root=Path(__file__).resolve().parent
frozen={
"ring":"533fc4cbf1ffc11eb42b73c7052596764d74245c7b3549ad1b903ae44bb626dc",
"ratio":"62873ee98e172d7f7f7b78d33aac17767dc10ec482ee2923786f05eb7d523463",
"movie":"8c1e44042fb831ad593f7f367d4fdcf7441561a8410ede0a06aaaf1d926e90ee"}
def compare_rows(a,b):
    def rows(path):
        with open(path,encoding='utf-8') as f:
            yield from csv.reader(f)
    for i,(left,right) in enumerate(zip(rows(a),rows(b),strict=True)):
        if i==0:
            assert left==right
        else:
            for x,y in zip(left,right,strict=True):
                if x!=y:
                    np.testing.assert_allclose(float(x),float(y),atol=2.e-8,rtol=1.e-7)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--simulate",nargs="+",choices=list(frozen),default=[])
    p.add_argument("--cpp",action="store_true")
    args=p.parse_args()
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE",None)
    py=[sys.executable,"-B"]
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        def run(command,**kw):
            return subprocess.run(command,env=env,cwd=root,check=True,**kw)
        if args.cpp:
            run(["g++","-O3","-std=c++17","-fopenmp","-Wall","-Wextra",
                 "-march=native","check_ring.cpp","-o",str(tmp/"check")])
            run([str(tmp/"check")])
        for name,digest in frozen.items():
            masked=root/(name+"_masked.csv")
            key=name+"_draw.txt"
            if hashlib.sha256(masked.read_bytes()).hexdigest()!=digest:
                raise ValueError("frozen output changed: "+name)
            if name in args.simulate:
                driver="movie_driver.py" if name=="movie" else "ring_driver.py"
                with (tmp/"predictions.csv").open("w") as out:
                    run(py+[driver,key]+(["--ratio"] if name=="ratio" else []),stdout=out)
                compare_rows(masked,tmp/"predictions.csv")
            r=run(py+[name+"_reveal.py",str(masked),key,str(tmp/"labels.csv")],
                  capture_output=True,text=True)
            compare_rows(root/(name+"_labels.csv"),tmp/"labels.csv")
            recorded=(root/(name+"_result.txt")).read_text()
            for x,y in zip(recorded.split(),r.stdout.split(),strict=True):
                if x!=y:
                    np.testing.assert_allclose(float(x),float(y),atol=2.e-6,rtol=1.e-5)
            print("OK",name,"frozen file, draw, labels and evaluation",flush=True)

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
