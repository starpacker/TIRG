"""Power bins of the complete signed S8+v8 transfer input."""
from pathlib import Path
import sys
dir8=Path(__file__).resolve().parent
sys.path.insert(0,str(dir8.parent/'density_oct'))
import generate as g
from generate import *
def loadlocal(w,name):
    old=g.folder8
    g.folder8=dir8
    try:return g.library(w,name)
    finally:g.folder8=old
def classify(w):
    api=loadlocal(w,'select')
    raw=(w/'source8').read_bytes()
    assert hashlib.sha256(raw).hexdigest()==json.loads((here/'sources.json').read_bytes())[2]['sha256']
    assert digest(w/'b8')==json.loads((folder8/'basis.json').read_bytes())['b8']
    assert digest(w/'x8_3')==json.loads((folder8/'action3.json').read_bytes())['steps'][-1]['trial']
    api.selection.argtypes=[ct.c_void_p]+[ct.c_char_p]*3+[ct.c_void_p]
    n=(ct.c_uint64*49)()
    try:rc=api.selection(raw,os.fsencode(w/'b8'),os.fsencode(w/'x8_3'),output(w,'signed8'),n)
    finally:close(api)
    assert not rc and sum(n)==31142228,rc
    return dict(sha256=digest(w/'signed8'),counts=list(n))
if __name__=='__main__':print(json.dumps(classify(Path(sys.argv[1])),indent=1))
