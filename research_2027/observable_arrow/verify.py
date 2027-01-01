"""Run deterministic checks in this directory and optionally reproduce the sampling trial."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--trial",action="store_true",help="also rerun the 600 harmonic trials")
    ap.add_argument("--quartic",action="store_true",help="also compile and run the nonlinear transfer test")
    args=ap.parse_args()
    root=Path(__file__).resolve().parent
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
    env.pop("PYTHONOPTIMIZE",None)
    for md in root.glob("*.md"):
        for link in re.findall(r"\[[^\]\n]*\]\(([^)\n]+)\)",md.read_text(encoding="utf-8")):
            if "://" not in link and not link.startswith(("#","../")) and re.search(r"\.[a-zA-Z0-9]+(?:#.*)?$",link):
                if not (root/link.split("#")[0]).exists():
                    raise FileNotFoundError(f"{md.name} refers to {link}")
    scripts=sorted(root.glob("check_*.py"))
    if len(scripts)<14:
        raise RuntimeError("missing checks")
    baselines={"check_pair.py":"pair_check.txt","check_angle.py":"angle_check.txt",
               "check_pooled.py":"pooled_check.txt","check_batch.py":"batch_check.txt",
               "pair_trial.py":"trial_output.txt"}
    if args.trial:
        scripts.append(root/"pair_trial.py")
    if args.quartic:
        with tempfile.TemporaryDirectory() as tmp:
            program=str(Path(tmp)/"check_split")
            subprocess.run(["g++","-std=c++17","-fopenmp","-O3","-Wall","-Wextra",
                            "check_split.cpp","-o",program],cwd=root,check=True)
            subprocess.run([program],check=True)
        scripts.append(root/"quartic_trial.py")
        baselines["quartic_trial.py"]="quartic_output.txt"
    for script in scripts:
        p=subprocess.run([sys.executable,"-B",script.name],cwd=root,env=env,
                         capture_output=True,text=True)
        if p.returncode:
            print(p.stdout)
            raise RuntimeError(script.name+"\n"+p.stderr)
        if script.name in baselines:
            import numpy as np
            pattern=r"(?:[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)"
            numbers=lambda s: np.array(list(map(float,re.findall(pattern,s))))
            ref=(root/baselines[script.name]).read_text()
            np.testing.assert_allclose(numbers(p.stdout),numbers(ref),rtol=2.e-5,atol=1.e-5)
        print("OK",script.name,flush=True)
    print("Verified",len(scripts),"programs. Numerical checks do not certify proofs.")


if __name__=="__main__":
    main()
