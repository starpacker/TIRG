"""Recompute the static, projection, pricing and continuous KL certificates."""
from pathlib import Path
import subprocess,sys,json
here=Path(__file__).resolve().parent
assert __debug__
def check(tag,path,*args):
    raw=subprocess.check_output([sys.executable,'-B','-X','utf8',str(here/path),*args])
    assert json.loads(raw)==json.loads((here/(tag+'.json')).read_bytes()),tag
    print(tag,'OK',flush=True)
if __name__=='__main__':
    if '--full' in sys.argv:
        check('static','../damped/static.py','62','.138')
        check('combined','../damped/static.py','62','.138','2')
        for k in ('basis','project','sensor','rate'):check(k,k+'.py')
    check('checked','result.py')
    check('audit','audit.py')
