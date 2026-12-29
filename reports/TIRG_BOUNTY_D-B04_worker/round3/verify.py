from pathlib import Path
import sys,hashlib,subprocess
r=Path(__file__).resolve().parent
for line in (r/'SHA256SUMS').read_text().splitlines():
    sha,f=line.split('  ',1)
    assert hashlib.sha256((r/f).read_bytes()).hexdigest()==sha
for p in sorted(r.glob('*/*.py')):
    data=subprocess.check_output([sys.executable,'-B',p.name],cwd=p.parent)
    assert data.strip()==p.with_suffix('.log').read_bytes().strip(),p
    print(p.name,'PASS')
