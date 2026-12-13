from pathlib import Path
from hashlib import sha256
import zipfile
for name,d in [('TIRG_ROADMAP.md','4afa4cf707ed823a4f36baf21d9855e16069594067ac223305259613225467a9'),('TIRG_Phase03_Fixed_Drive_Closeout.zip','671cedd1f360276f5bd73b2e9a1c44dde0cd1d4e84351922678258805f4c9397')]:
 assert sha256(Path(name).read_bytes()).hexdigest()==d
records={f:k for k,f in map(str.split,Path('recovery012/original.manifest').read_text().splitlines())}
for line in Path('recovery012/MANIFEST').read_text().splitlines():
 k,f=line.split();assert records[f]==k==sha256(Path('recovery012',f).read_bytes()).hexdigest()
assert Path('anchor.npz').read_bytes()==Path('recovery012/anchor.npz').read_bytes()
original=Path('../TIRG_D_ITER_012.zip')
if original.exists():
 assert sha256(original.read_bytes()).hexdigest()=='004ff6fa9934261e089840be086d5856f02fec6a68e175196c9983155cd4ee5e'
 with zipfile.ZipFile(original) as z:
  failed=[f for f,k in records.items() if sha256(z.read('iter012/'+f)).hexdigest()!=k]
  print(len(records),failed)
  assert failed==['grid.jsonl']
print('Verified frozen roadmap, closeout and 12 original files for 012.')
