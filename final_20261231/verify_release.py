#!/usr/bin/env python3
"""Repeat TIRG's deterministic closeout checks without any physical integration.

Default uses pinned Git objects; alternative --source-dir checks a prepared
source tree (as in G_CLEAN_REPLAY). No network, no confirmation data, no writes
to the repository. Requires Python 3.10+ and NumPy/SciPy.
"""
from __future__ import annotations
import argparse, hashlib, json, math, os, pathlib, subprocess, sys, tempfile

MAIN_REF="00fc3923e2b03556e42c882790c00d6dfefaee78"
ASSIST_REF="7e25e493287d20f15c5227a8a7d91768010af3e1"
WINDOW_REF="bed4e87ff8e199105ff29c30e9aaf2bd6f61d8ce"
ASSIST_PREFIX="final_20261231/ANALYTIC_ASSIST/"
WINDOW_FILES={
    "moving/check_joint_window.py":"63bba6a4de1f83809a4cd8ee8dece47246dc50fa309b6779b5fc7d82a9a680d5",
    "moving_static/check_volume.py":"6066675e05306d1c76d39e152950628000575bb550cfe86fb469fb8acfed42cd",
}
HERE=pathlib.Path(__file__).resolve()
REPO=HERE.parents[1]


def get_git(repo: pathlib.Path, ref: str, rel: str) -> bytes:
    try:
        return subprocess.check_output(["git","show",f"{ref}:{rel}"],cwd=repo,
                                       stderr=subprocess.PIPE)
    except subprocess.CalledProcessError as e:
        raise RuntimeError(f"Missing pinned Git object/path {ref}:{rel}. "
                           "Fetch the research branches before replay; no fallback to mutable HEAD.") from e


def safe_rel(name: str) -> pathlib.PurePosixPath:
    rel=pathlib.PurePosixPath(name)
    if rel.is_absolute() or ".." in rel.parts:
        raise ValueError(f"Unsafe manifest path {name}")
    return rel

def digest(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def install(root: pathlib.Path, rel: str, data: bytes, expected: str) -> None:
    p=root/safe_rel(rel)
    if digest(data)!=expected:
        raise ValueError(f"Input digest mismatch: {rel}")
    p.parent.mkdir(parents=True,exist_ok=True)
    p.write_bytes(data)


def run(root: pathlib.Path, path: str, args=(), output: pathlib.Path|None=None) -> str:
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    proc=subprocess.run([sys.executable,"-B",path,*map(str,args)],cwd=root,env=env,
                        stdout=subprocess.PIPE,stderr=subprocess.STDOUT,check=False)
    text=proc.stdout.decode(errors="replace")
    if output:output.write_bytes(proc.stdout)
    if proc.returncode:
        print(text,file=sys.stderr)
        raise RuntimeError(f"Replay failed: {path} ({proc.returncode})")
    return text


def numerical_equal(x,y):
    if isinstance(x,dict):
        if x.keys()!=y.keys():raise ValueError("Dictionary keys mismatch.")
        for k in x:numerical_equal(x[k],y[k])
    elif isinstance(x,list):
        if not isinstance(y,list) or len(x)!=len(y):raise ValueError("List length mismatch.")
        for a,b in zip(x,y):numerical_equal(a,b)
    elif isinstance(x,(int,float)) and not isinstance(x,bool):
        if not math.isclose(x,y,rel_tol=1e-9,abs_tol=1e-12):raise ValueError((x,y))
    elif x!=y:raise ValueError((x,y))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo",type=pathlib.Path,default=REPO)
    p.add_argument("--manifest",type=pathlib.Path,default=HERE.parent/"G_CLEAN_REPLAY"/"SOURCE_MANIFEST.sha256")
    p.add_argument("--source-dir",type=pathlib.Path,help="prepared directory with existing exact 119 replay inputs")
    p.add_argument("--window-source-dir",type=pathlib.Path,help="directory containing exact two explicit-window verifier scripts by basename")
    p.add_argument("--output",type=pathlib.Path,help="new output folder for logs; default temporary directory")
    args=p.parse_args()
    rows=[line.split("  ",1) for line in args.manifest.read_text().splitlines()]
    if len(rows)!=119:raise ValueError("Expected 119 pinned inputs")
    with tempfile.TemporaryDirectory(prefix="tirg_verified_") as tmp:
        root=pathlib.Path(tmp)
        logs=args.output.resolve() if args.output else root/"logs"
        logs.mkdir(parents=True,exist_ok=True)
        for expected,rel in rows:
            ref=ASSIST_REF if rel.startswith(ASSIST_PREFIX) else MAIN_REF
            b=(args.source_dir/safe_rel(rel)).read_bytes() if args.source_dir else get_git(args.repo,ref,rel)
            install(root,rel,b,expected)
        print("119/119 immutable source hashes verified",flush=True)
        for file,s in WINDOW_FILES.items():
            b=(args.window_source_dir/pathlib.Path(file).name).read_bytes() if args.window_source_dir else get_git(args.repo,WINDOW_REF,ASSIST_PREFIX+file)
            install(root,"latest_window/"+file,b,s)
        a=run(root,ASSIST_PREFIX+"replay.py",[root],logs/"collaborator_replay.txt")
        assert a.count("Running ")==80 and "SHA256 verified for 20 upstream receipts." in a and "All replay checks passed." in a
        print("80/80 collaborator entries and 20 receipts",flush=True)
        for pth in WINDOW_FILES:
            a=run(root,"latest_window/"+pth,output=logs/pathlib.Path(pth).name.replace(".py",".txt"))
            if "PASS;" not in a:raise RuntimeError("No explicit-window PASS")
        print("Latest 1/800 window and probe-limit arithmetic passed",flush=True)
        pref="final_20261231/"
        a=run(root,pref+"ROUND_127_ORIGINAL_NOISY_SHORT_GAP_ORDER/verify.py",output=logs/"R127.txt")
        assert "ratio" in a;print(a.strip())
        a=run(root,pref+"ROUND_122_ORIGINAL_FINITE_CURL_EPR/certificate.py",output=logs/"R122.json")
        assert a.encode()==(root/(pref+"ROUND_122_ORIGINAL_FINITE_CURL_EPR/CERTIFICATE.json")).read_bytes()
        print("R122 exact rational JSON byte match",flush=True)
        pairs=[
          ("E_M2_STATIC_FISHER_REPLAY/check.py","E_M2_STATIC_FISHER_REPLAY/result.json","E_static.json"),
          ("E_M2_FINITE_LAG_GALERKIN/lag_replay.py","E_M2_FINITE_LAG_GALERKIN/lag_result.json","E_lag.json"),
          ("F_ANALYTIC_CHECKS/curvature.py","F_ANALYTIC_CHECKS/curvature_result.json","F_curvature.json")
        ]
        for script,receipt,log in pairs:
            a=run(root,pref+script,output=logs/log);b=(root/(pref+receipt)).read_text()
            numerical_equal(json.loads(a),json.loads(b))
            print(log,"numeric match; byte match =",a==b,flush=True)
        a=json.loads(run(root,pref+"F_ANALYTIC_CHECKS/m3_cycle.py",output=logs/"F_M3.json"))
        b=json.loads((root/(pref+"F_ANALYTIC_CHECKS/m3_cycle_crosscheck.json")).read_text())
        if len(a)!=len(b):raise ValueError("M3 row count mismatch")
        for u,v in zip(a,b):
            for k in ("K","q","A","closed_form_A","local_lower","reciprocal_affinity"):numerical_equal(u[k],v[k])
        print("F M3 frozen-rate cycle receipt match")
        print("All requested deterministic replay checks passed. This is NOT Gate D or a new physical confirmation.")
        if args.output: print("Log directory:",logs)
if __name__=="__main__":main()
