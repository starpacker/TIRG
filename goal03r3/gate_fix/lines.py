"""Original fixed-sign B option representation, using only the 338 rows."""
from pathlib import Path
from functools import lru_cache
from importlib.util import spec_from_file_location,module_from_spec
here=Path(__file__).resolve().parent
spec=spec_from_file_location("label_options",here.parent/"label/pay.py")
model=module_from_spec(spec)
spec.loader.exec_module(model)
@lru_cache(None)
def profiles():
    assert min(model.EX)==400 and max(model.EX)==4700
    grid=model.select()
    assert all(i<j for (i,_,_),(j,_,_) in zip(grid,grid[1:]))
    assert all(400<=j<=4700 for _,j,_ in grid)
    points=[model.option(*r)[:2] for r in grid]
    return model.profiles(points)["JS"]
def bound(upper):
    return min((c*upper+b).b for c,b in profiles().values())
if __name__=="__main__":
    p=profiles()
    print('number of 338-only lines',len(p))
    for x in ['.0015','.003','.005','.007','.01']:
        print(x,bound(model.R(x)))
