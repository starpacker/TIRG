"""Update only two explicitly named inputs to the existing population combination."""
from pathlib import Path
import sys,json
home=Path(__file__).resolve().parent
sys.path.insert(0,str(home.parent/'density_movie'))
import interval
def compute():
    read=interval.readfile
    change={'density_visible_flow/prices':'density_visible_sector/checked',
            'density_history_filter/joint':'density_history_schmidt/checked'}
    def replace(path):
        return read(change.get(path,path))
    before=interval.combine()
    assert before==read('density_movie/latest')
    try:
        interval.readfile=replace
        result=interval.combine()
    finally:
        interval.readfile=read
    for cam,item in result['stationary'].items():
        prior=before['stationary'][cam]['stationary']
        assert item['stationary'][0]==prior[0]
        assert interval.F(item['stationary'][1])<interval.F(prior[1])
        item['prior_movie']=prior
    result['inputs']=change
    result['prior_movie']=before['ss_contrast']
    return result
if __name__=='__main__':
    obj=compute()
    if (home/'result.json').is_file():assert obj==json.loads((home/'result.json').read_bytes())
    print(json.dumps(obj,indent=1))
