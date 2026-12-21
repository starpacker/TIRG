"""Second symmetric integer multiplication, using the previous solution as control."""
from pathlib import Path
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'density_negative'))
import recheck as r
def run(space,name):
    base=r.data
    def data(x):
        return base(x.replace('density_project/',name+'/'))
    r.data=data
    try:ans=r.verify(space)
    finally:r.data=base
    assert ans['density_negative']==base('density_negative/independent')['density_negative']
    return ans['density_project']
if __name__=='__main__':print(r.json.dumps(run(Path(sys.argv[1]),sys.argv[2]),indent=1))
