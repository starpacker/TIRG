"""Run all independent deterministic replays with a standard Python 3.10+."""
import hashlib
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
def main():
    repo = Path(sys.argv[1]).resolve() if len(sys.argv)>1 else HERE.parents[1]
    rows = (HERE/'INPUT_SHA256').read_text(encoding='ascii').splitlines()
    if len(rows)!=20:
        raise RuntimeError('Unexpected input count')
    for row in rows:
        digest, rel = row.split('  ',1)
        if hashlib.sha256((repo/rel).read_bytes()).hexdigest()!=digest:
            raise ValueError('Archived input has changed. Review before replay: '+rel)
    print('SHA256 verified for 20 upstream receipts.', flush=True)
    tests = ['tangent/check_sync_hardy.py','tangent/check_bootstrap.py','drift/check_drift.py',
             'clock/verify_clock.py','clock/verify_geometry.py',
             'response/check_response.py','response/check_weighted_score.py',
             'response/check_adaptive.py','response/check_full.py','audit/test_decide_b.py',
             'audit/gapped_r3.py']
    for test in tests:
        path=HERE/test
        print('Running '+test,flush=True)
        args=[str(repo)] if test.endswith('gapped_r3.py') else []
        subprocess.run([sys.executable,'-B',str(path),*args],cwd=path.parent,check=True)
    print('All replay checks passed. This checks the receipts and selected algebra, not Gate D.')
if __name__=='__main__':
    main()

