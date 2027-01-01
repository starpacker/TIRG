"""Run exact certificates and optional numerical checks. Does not modify archives."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

base = Path(__file__).resolve().parent
def require(condition, context):
    if not condition:
        raise RuntimeError(context)

def source_checks():
    seen = set()
    for line in (base/"SHA256SUMS").read_text().splitlines():
        digest, filename = line.split("  ",1)
        data = (base/filename).read_bytes()
        require(hashlib.sha256(data).hexdigest()==digest,filename+": hash")
        seen.add(filename)
    require({p.name for p in base.iterdir() if p.suffix in {".md",".py",".json",".txt"}}<=seen,
            "unlisted source or report")
    for p in base.glob("*.md"):
        data = p.read_text(encoding="utf-8")
        for name in re.findall(r"\]\(([^)#\s]+)",data):
            if not name.startswith("https://"):
                require((base/name).exists(),p.name+" missing local reference "+name)
        require(data.count("$$")%2==0,p.name+" math blocks")
    print("PASS manifest",len(seen),"files, local references")

def execute(stem):
    return subprocess.check_output([sys.executable,"-B",str(base/(stem+".py"))],
                                   cwd=base,text=True,
                                   env={**os.environ,"OPENBLAS_NUM_THREADS":"1",
                                        "MKL_NUM_THREADS":"1","OMP_NUM_THREADS":"1"})

def close(x,y,where):
    if isinstance(x,dict):
        require(x.keys()==y.keys(),where)
        for key in x:
            close(x[key],y[key],where+"."+key)
    elif isinstance(x,(float,int)):
        require(math.isclose(x,y,rel_tol=2e-8,abs_tol=1e-12),where)
    else:
        require(x==y,where)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--numeric",action="store_true",help="also run SciPy checks")
    parser.add_argument("--replay",action="store_true",help="also replay 112 archived trajectories in Node.js")
    args=parser.parse_args()
    source_checks()
    for stem in ("finite_lag","clip2","b_static","b_lag","b_mode","b_bias","b_clip2",
                 "b_endpoints","subsets","tradeoff"):
        actual=execute(stem)
        require(actual==(base/(stem+".txt")).read_text(),stem+" report mismatch")
        print("PASS",stem)
    if args.numeric:
        close(json.loads(execute("orbit")),json.loads((base/"orbit.json").read_text()),"orbit")
        print("PASS orbit quadrature")
        out,ref=execute("embedding").splitlines(),(base/"embedding.txt").read_text().splitlines()
        require(len(out)==len(ref),"embedding rows")
        for got,expected in zip(out,ref):
            if expected[0].isdigit():
                a,b=got.split(),expected.split()
                require(len(a)==len(b) and a[0]==b[0] and all(
                    math.isclose(float(x),float(y),abs_tol=2e-6,rel_tol=1e-8)
                    for x,y in zip(a[1:],b[1:])),expected)
            else:
                require(got==expected,expected)
        print("PASS embedding matrix exponentials")
    if args.replay:
        report=json.loads(execute("replay"))
        require(len(report["comparisons"])==7,"archived outputs")
        print("PASS replay",report["node"],"max abs",
              max(row["max_abs"] for row in report["comparisons"].values()))

if __name__=="__main__":
    main()
