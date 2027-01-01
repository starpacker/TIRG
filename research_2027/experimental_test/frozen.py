"""Pre-data protocol. Python 3.10+, NumPy. No data lookup until invoked explicitly."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import urllib.request
import zipfile
import numpy as np

GROUPS = dict(live=(46, "cf69304f2f79ad9f111189a73c8a6bd8"),
              de=(56, "d15f558da800d78b94885d320c4d2007"))
KS = range(1, 101)
LAM = (.5, .9, .99)
Q = .22
ALPHA = .01
M = sum(x[0] for x in GROUPS.values()) * len(KS) * len(LAM) * 2
CUT = math.log(M / ALPHA)
RATE = 200

def archive(root, group):
    name = "230530_csv_" + group + "_scaled.zip"
    path = Path(root) / name
    if not path.is_file():
        path.parent.mkdir(parents=True, exist_ok=True)
        url = "https://zenodo.org/records/15098911/files/" + name + "?download=1"
        with urllib.request.urlopen(url, timeout=240) as response:
            raw = response.read()
        if hashlib.md5(raw).hexdigest() != GROUPS[group][1]:
            raise ValueError("input digest mismatch")
        path.write_bytes(raw)
    data = path.read_bytes()
    if hashlib.md5(data).hexdigest() != GROUPS[group][1]:
        raise ValueError("input digest mismatch")
    return zipfile.ZipFile(path), hashlib.sha256(data).hexdigest()

def decode(data):
    reader = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    fields = ["time", "posterior_x", "base_x"]
    if not set(fields) <= set(reader.fieldnames):
        raise KeyError(str(reader.fieldnames))
    vals = np.array([[float(r[f] or "nan") for f in fields] for r in reader])
    if len(vals) < 202 or not np.isfinite(vals).all():
        raise ValueError("short or missing")
    t, x, y = vals.T
    if not np.all(np.abs(np.diff(t) - 1/RATE) <= 1e-5):
        raise ValueError("irregular clock")
    return x >= y, int(np.count_nonzero(x == y))

def pair(bits, k):
    n = len(bits) - k
    positive = int(bits[:-k].sum() + bits[k:].sum())
    diff = int(np.count_nonzero(bits[:-k] != bits[k:]))
    den = positive * (2*n - positive)
    rho = 1 - 2*n*diff/den if den else None
    # integer comparisons, no floating point ambiguity at zero correlation
    ok = 0 < 2*n*diff < den
    return [positive, diff, rho, bool(ok)]

def logs(counts, step):
    n00, n01, n11 = counts
    r = Q/(1-Q)
    return [(n00*math.log1p(-l*r*r) + n01*math.log1p(l*r)
             + n11*math.log1p(-l))/step for l in LAM]

def scores(bits, k):
    p, r = pair(bits, k), pair(bits, 2*k)
    u = bits[k:] != bits[:-k]
    hist, ll = [], []
    for step in (k, k+1):
        a, b = u[:-step], u[step:]
        n11 = int(np.count_nonzero(a & b))
        n01 = int(np.count_nonzero(a != b))
        counts = [len(a) - n11 - n01, n01, n11]
        hist.append(counts)
        ll.append(logs(counts, step))
    valid = p[3] and r[3]
    best = max(range(len(LAM)), key=lambda j: min(ll[0][j], ll[1][j]))
    worst = min(ll[0][best], ll[1][best])
    return dict(k=k, pair=p, pair2=r, hist=hist, logs=ll, index=best, L=worst,
                eligible=valid, passed=valid and worst >= CUT)

def analyze(files, n):
    result = []
    for name, data in files:
        try:
            b, ties = decode(data)
        except ValueError as err:
            result.append(dict(file=name, failed=str(err), choices=[]))
            continue
        grid = [scores(b, k) for k in KS]
        eligible = [z for z in grid if z['eligible']]
        best = max(eligible, key=lambda x:x['L'], default=None)
        result.append(dict(file=name, frames=len(b), ties=ties,
                           choices=[z["k"] for z in grid if z["passed"]],
                           best=best, grid=grid))
    if len(result) != n:
        raise ValueError(f"expected {n}, found {len(result)}")
    return result

def summarize(group, result, digest, transfer=None):
    tally = [sum(k in r['choices'] for r in result) for k in KS]
    mode = tally.index(max(tally)) + 1
    total = sum(bool(r['choices']) for r in result)
    d = dict(group=group, sha256=digest, N=len(result), passes=total,
             strict_majority=2*total>len(result), invalid=sum('failed' in r for r in result),
             cut=CUT, M=M, grid_passes=tally, best_common_k=mode, best_common_n=max(tally))
    if transfer is not None:
        d.update(transfer_k=transfer, transfer_n=tally[transfer-1],
                 transfer_pass=4*tally[transfer-1]>=len(result))
    return d

def save(obj, path):
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False)+"\n",
                          encoding='utf-8')

def run(root, out, group):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    transfer = None
    if group == 'de':
        transfer = json.loads((out / 'live_summary.json').read_text())['best_common_k']
    archive_file, digest = archive(root, group)
    with archive_file as z:
        files = ((s, z.read(s)) for s in sorted(z.namelist())
                 if s.lower().endswith('.csv') and not any(
                    p.startswith('.') or p=='__MACOSX' for p in s.split('/')))
        records = analyze(files, GROUPS[group][0])
    summary = summarize(group, records, digest, transfer)
    save(records, out / (group+'_grid.json'))
    save(summary, out / (group+'_summary.json'))
    print({k:v for k,v in summary.items() if k != 'grid_passes'})

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("group", choices=GROUPS)
    parser.add_argument("--data", default="data")
    parser.add_argument("--out", default="out")
    args = parser.parse_args()
    run(args.data, args.out, args.group)
