"""Offline. Recompute all new checks, and the previous proofs if requested."""
from pathlib import Path
import hashlib,sys,subprocess
r=Path(__file__).resolve().parent
if not __debug__: raise RuntimeError("Do not disable assertions.")
if (r/'SHA256SUMS').exists():
    for row in (r/'SHA256SUMS').read_text().splitlines():
        expected,key=row.split('  ',1)
        if hashlib.sha256((r/key).read_bytes()).hexdigest()!=expected:
            raise RuntimeError('digest mismatch '+key)
for name in ('conditional/check.py','moments/signed.py','root/check.py','root/window.py','root/join.py'):
    path=r/name
    result=subprocess.check_output([sys.executable,'-B',path.name],cwd=path.parent)
    if result.strip()!=path.with_suffix('.log').read_bytes().strip():
        raise RuntimeError('log mismatch '+name)
    print(name,'PASS',flush=True)
if '--prior' in sys.argv:
    result=subprocess.check_output([sys.executable,'-B','verify.py'],cwd=r/'prior')
    if result.strip()!=(r/'prior/verify.log').read_bytes().strip():raise RuntimeError('prior log mismatch')
    print('Prior 15 checks PASS',flush=True)
print('Only algebraic and interval checks. No physical trajectory or confirmation data.')
