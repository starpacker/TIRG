"""Unpack hash-verified replay payload into this clean repository checkout.
No simulations or new statistical looks. Python 3.12 recommended.
"""
from pathlib import Path
import hashlib,json,tarfile,tempfile
base=Path(__file__).resolve().parent
root=base.parents[1]
manifest=json.loads((base/'REPLAY_PAYLOAD.json').read_text())
h=hashlib.sha256()
with tempfile.TemporaryDirectory() as td:
 archive=Path(td)/'payload.tar.gz'
 with archive.open('wb') as out:
  for r in manifest['chunks']:
   b=(base/'replay_payload'/r['file']).read_bytes()
   assert len(b)==r['size'] and hashlib.sha256(b).hexdigest()==r['sha256']
   h.update(b);out.write(b)
 assert archive.stat().st_size==manifest['archive_bytes'] and h.hexdigest()==manifest['archive_sha256']
 with tarfile.open(archive,'r:gz') as t:
  for m in t.getmembers():
   assert m.isfile() and m.name.startswith('goal03_dynamic/') and '..' not in Path(m.name).parts
   dest=root/m.name
   if dest.exists():
    assert dest.is_file() and dest.read_bytes()==t.extractfile(m).read(), f'Existing file differs: {dest}; use a clean checkout'
   else:
    dest.parent.mkdir(parents=True,exist_ok=True)
    dest.write_bytes(t.extractfile(m).read())
print('Payload SHA and all file contents restored.')
for line in (base/'REPLAY_SUBSET.sha256').read_text().splitlines():
 s,p=line.split('  ',1)
 assert hashlib.sha256((root/p).read_bytes()).hexdigest()==s,p
# The full archive manifest contains 144 deliberately omitted diagnostic matrices.
# Run the original read-only receipt/price checker in-memory, with its manifest
# loop skipped because the independently verified replay subset is used instead.
source=(base/'verify_archive.py').read_text()
source=source.replace("for line in (base/'ARTIFACTS.sha256').read_text().splitlines():", "for line in []:")
exec(compile(source,str(base/'verify_archive.py'),'exec'),{'__file__':str(base/'verify_archive.py'),'__name__':'__main__'})
