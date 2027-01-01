"""Run all archived fixed-axis programs in a fresh directory. Python 3.10+, Node.js."""
from __future__ import annotations
import csv
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET

src = Path(__file__).resolve().parents[1] / "fixed_axis"
def read(path):
    return path.read_text(encoding="utf-8")
def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()
def require(test, detail):
    if not test:
        raise ValueError(detail)
def fields(path):
    if path.suffix == ".csv":
        rows = list(csv.DictReader(read(path).splitlines()))
        return {f"{j}.{k}":v for j,row in enumerate(rows) for k,v in row.items()}
    if path.suffix == ".svg":
        nodes = list(ET.fromstring(read(path)).iter())
        out = {}
        for j,e in enumerate(nodes):
            out[f"{j}.tag"]=e.tag
            out[f"{j}.text"]=(e.text or "").strip()
            for k,v in e.attrib.items():
                out[f"{j}.{k}"]=v
        return out
    def walk(x, key):
        if isinstance(x, dict):
            for k,v in x.items(): yield from walk(v, f"{key}.{k}")
        elif isinstance(x, list):
            for j,v in enumerate(x): yield from walk(v, f"{key}.{j}")
        else:
            yield key,x
    return dict(walk(json.loads(read(path)), "root"))

def compare(a,b):
    x,y=fields(a),fields(b)
    require(x.keys()==y.keys(), a.name+" schema")
    diffs = [(0., "exact")]
    for key,v in x.items():
        if v==y[key]: continue
        p,q = float(v),float(y[key])
        err=abs(p-q)
        require(math.isfinite(err) and err<=1e-8, (key,p,q))
        diffs.append((err,key))
    return {"different_fields": len(diffs)-1, "max_abs": max(diffs)[0],
            "field":max(diffs)[1], "replay_sha256":sha(b)}

def main():
    commands={"films.csv":["axis.js"],"static.json":["cube.js","--static"],
              "cubes.csv":["cube.js"],"cadence.csv":["cadence.js"],
              "summary.json":["verify.js"],"cadence.json":["cadence_report.js"],
              "movies.svg":["plot.js"]}
    hashes=read(src/"SHA256SUMS").splitlines()
    for line in hashes:
        digest, name = line.split("  ",1)
        require(sha(src/name)==digest, name+" source changed")
    results={"source_files":len(hashes), "node":subprocess.check_output(
        ["node","--version"],text=True).strip(),"comparisons":{}}
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for p in src.glob("*.js"): shutil.copyfile(p,d/p.name)
        for name,args in commands.items():
            with (d/name).open("wb") as out:
                subprocess.run(["node",*args],cwd=d,stdout=out,check=True)
            results["comparisons"][name]=compare(src/name,d/name)
    print(json.dumps(results,indent=2))
if __name__=="__main__": main()
