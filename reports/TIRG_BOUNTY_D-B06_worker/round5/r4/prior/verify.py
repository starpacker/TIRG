"""Reproduce only proof checks, without modifying data or invoking any physical simulation."""
import subprocess,sys,pathlib,hashlib,json
r=pathlib.Path(__file__).resolve().parent
if (r/'SHA256SUMS').exists():
    for line in (r/'SHA256SUMS').read_text().splitlines():
        sha,f=line.split('  ',1)
        assert hashlib.sha256((r/f).read_bytes()).hexdigest()==sha,f
rows=json.loads((r/'REMOTE_COMMITS.json').read_text())
for a in rows:
    prev=a['base']
    for c in a['commits']:
        assert prev==c['parent']
        prev=c['sha']
    assert prev==a['remote'] and a['verified']
    print(a['id'],prev,'receipt chain OK',flush=True)
for folder in ('surface','xi','mask'):
    for path in sorted((r/folder).glob('*.py')):
        data=subprocess.check_output([sys.executable,'-B',path.name],cwd=path.parent)
        assert data.strip()==path.with_suffix('.log').read_bytes().strip(),path.name
        print(folder,path.name,'PASS',flush=True)
subprocess.run([sys.executable,'-B','verify_all.py'],cwd=r/'R2_inputs',check=True)
print('Local receipts and algebra only. No GitHub call or dynamics.')
