"""Read-only checkpoint status and hashes. No integration or event evaluation."""
from pathlib import Path
from hashlib import sha256
from tempfile import gettempdir
root=Path(__file__).resolve().parent
path=Path(gettempdir())/'tirg_weakdual_01'
def status():
    print('checkpoints',path)
    for name,n in [('tail',256),('main',64),('supp',256)]:
        have=[k for k in range(n) if (path/('%s_%03d.npz'%(name,k))).is_file()]
        print(name,len(have),n)
    for name in ['upper.npz','main.npz','m_counts.npz','supplement.npz']:
        if (root/name).exists():print(name,sha256((root/name).read_bytes()).hexdigest())
    old=(root/'freeze.sha256').read_text(encoding='utf-8-sig').replace(' center.py',' center.frozen')
    current=(root/'arith.sha256').read_text(encoding='utf-8-sig')
    for row in (old+'\n'+current).splitlines():
        if not row.strip():continue
        hash0,name=row.split()
        for parent in [root,root.parent/'bridge',root.parent/'adjoint',root.parent/'duality']:
            if (parent/name).exists():break
        raw=(parent/name).read_bytes()
        options=[raw,raw.replace(b'\r\n',b'\n'),raw.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')]
        if not any(sha256(x).hexdigest().upper()==hash0 for x in options):
            print('HASH MISMATCH',parent/name)
if __name__=='__main__':status()
