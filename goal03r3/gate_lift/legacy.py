"""Reprice without the obsolete 283 candidate, freezing everything else."""
from pathlib import Path
import sys,hashlib
here=Path(__file__).resolve().parent
old=here.parent/'gate_fix'
sys.path.insert(0,str(old))
def load():
    for source in [here/'freeze.sha256',old/'freeze.sha256']:
        for row in source.read_text().splitlines():
            h,f=row.split()
            assert hashlib.sha256((source.parent/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest()==h
    src=(old/'price.py').read_text()
    assert src.count('283')==2
    src=src.replace('(199,204,283)','(199,204)').replace(',other[283][i]','')
    assert '283' not in src
    g={'__file__':str(here/'legacy.py'),'__name__':'gate_lift'}
    exec(src,g)
    return g
if __name__=='__main__':
    g=load()
    if '--products' in sys.argv:g['run']()
    print('best',g['price']())
