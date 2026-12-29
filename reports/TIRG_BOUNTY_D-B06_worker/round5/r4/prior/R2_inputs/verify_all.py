"""Offline proof checks. Does not execute archived experiments or modify Git."""
import subprocess as sp,sys
from pathlib import Path
import hashlib,json
root=Path(__file__).resolve().parent
def hashes(folder):
    for line in (folder/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split('  ',1)
        if hashlib.sha256((folder/name).read_bytes()).hexdigest()!=expected:
            raise RuntimeError('wrong digest '+name)
hashes(root)
for row in json.loads((root/'commits.json').read_text()):
    folder=root/'reports'/('TIRG_BOUNTY_'+row['id']+'_worker')
    hashes(folder)
    header=(root/'bundles'/(row['id']+'.bundle')).read_bytes().split(b'\n\n',1)[0].decode()
    if ('-'+row['base']+' ') not in header or (row['tip']+' refs/heads/'+row['branch']) not in header:
        raise RuntimeError('bundle header mismatch')

    for file in sorted(folder.glob("*.py")):
        data=sp.check_output([sys.executable,'-B',file.name],cwd=folder)
        if data.strip()!=file.with_suffix('.log').read_bytes().strip():
            raise RuntimeError('log mismatch: '+file.name)
        print(row['id'],file.name,'PASS',flush=True)
print('All recorded outputs match. Checks cover algebra and endpoint propagation only.')
